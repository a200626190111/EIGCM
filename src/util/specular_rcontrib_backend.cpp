#include "specular_rcontrib_backend.h"
#ifdef _WIN32
#include "specular_windows.h"
#include "random.h"
#endif

#include "RcontribSimulManager.h"
#include "func.h"
#include "object.h"
#include "otspecial.h"
#include "otypes.h"
#include "ray.h"
#include "rterror.h"
#include "source.h"
#include "standard.h"

#include <cerrno>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {

std::set<std::string> path_reflection_modifiers;

bool prune_terminal_rough = false;

// In this restricted scene a Gaussian child cannot contribute to a 1R
// target. Radiance excludes stray specular hits on a light (badcomponent
// in source.c). A further shadow/reflection event would be a second bounce.
// The explicit direct-light sample at the first hit is still required.
bool simple_solar_scene()
{
    if (!direct_specular_only || dstrsrc != 0.0 || ambounce != 0 ||
            shadthresh != 0.0 || shadcert != 1.0 || maxdepth <= 0 ||
            cextinction[0] || cextinction[1] || cextinction[2])
        return false;
    for (OBJECT i = 0; i < nobjects; ++i) {
        OBJREC *obj = objptr(i);
        switch (obj->otype) {
        case OBJ_FACE: case OBJ_RING: case OBJ_CONE: case OBJ_CYLINDER:
        case OBJ_CUP: case OBJ_TUBE: case OBJ_SPHERE: case OBJ_BUBBLE:
            // No local light geometry or unfamiliar material chains.
            if (obj->omod != OVOID) {
                const OBJREC *m = findmaterial(obj);
                if (!m || (m->otype != MAT_PLASTIC && m->otype != MAT_METAL &&
                           m->otype != MAT_GLASS))
                    return false;
            }
            break;
        case MOD_ALIAS: case MAT_PLASTIC: case MAT_METAL: case MAT_GLASS:
        case MAT_LIGHT:
            break;
        case OBJ_SOURCE:
            if (obj->omod == OVOID || objptr(obj->omod)->otype != MAT_LIGHT)
                return false;
            break;
        default:
            return false;
        }
    }
    return true;
}

int reject_specular_path(RAY *ray)
{
    /* Some direct-light callers do not inspect rayorigin()'s return value.
     * Preserve rejection in the ray state so the terminal contribution
     * callback cannot accept this branch. */
    ray->rpath_depth = ~0u;
    return 0;
}

int check_specular_path_spawn(RAY *ray, const RAY *parent)
{
    if (!ray || !parent || !parent->rpath_orders)
        return 1;

    if (!(ray->rtype & RAYREFL))
        return 1;
    if (prune_terminal_rough && parent->rpath_orders == 1u &&
            ray->rtype == RSPECULAR && parent->rtarget >= 0)
        return reject_specular_path(ray);
    if (ray->rtype & RAMBIENT)
        return reject_specular_path(ray);

    OBJREC *material = parent->ro ? findmaterial(parent->ro) : NULL;
    if (!material || !material->oname)
        return reject_specular_path(ray);
    const std::string name(material->oname);
    if (!path_reflection_modifiers.count(name))
        return reject_specular_path(ray);

    if (parent->rpath_depth == ~0u)
        return reject_specular_path(ray);
    const unsigned int next_depth = parent->rpath_depth + 1u;
    if (next_depth > 8u*sizeof(parent->rpath_orders) ||
            !(parent->rpath_orders >> (next_depth-1u)))
        return reject_specular_path(ray);
    ray->rpath_depth = next_depth;
    return 1;
}

RdataShare *anonymous_data_share(const char *, RCOutputOp, size_t size)
{
    return new RdataShareMap(
        NULL, RDSread | RDSwrite | RDSextend, size);
}

void set_rcontrib_defaults()
{
    do_irrad = 0;
    rand_samp = 1;
    dstrsrc = 0.9;
    shadthresh = 0.0;
    shadcert = 0.75;
    directrelay = 3;
    vspretest = 512;
    directvis = 1;
    srcsizerat = 0.2;
    specthresh = 0.02;
    specjitter = 1.0;
    backvis = 1;
    maxdepth = -10;
    minweight = 2.0e-3;
    ambacc = 0.0;
    ambres = 256;
    ambdiv = 350;
    ambssamp = 0;
    ambounce = 1;
}

void apply_render_options(const std::vector<std::string> &options)
{
    std::vector<char *> arguments;
    arguments.reserve(options.size());
    for (std::size_t i = 0; i < options.size(); ++i)
        arguments.push_back(const_cast<char *>(options[i].c_str()));

    for (std::size_t i = 0; i < arguments.size();) {
        const int consumed = getrenderopt(
            static_cast<int>(arguments.size() - i), arguments.data() + i);
        if (consumed < 0)
            throw std::runtime_error(
                "unsupported built-in rcontrib option '" + options[i] + "'");
        i += static_cast<std::size_t>(consumed + 1);
    }

    shadthresh = 0.0;
    ambssamp = 0;
    ambacc = 0.0;
}

double maximum3(double a, double b, double c)
{
    return std::max(a, std::max(b, c));
}

SpecularMaterialInfo inspect_material(const OBJREC *material)
{
    SpecularMaterialInfo info;
    info.name = material && material->oname ? material->oname : "";
    info.type = material ? ofun[material->otype].funame : "unknown";
    info.material_class = SPECULAR_MATERIAL_NONE;
    info.roughness = 0.0;
    info.specular_fraction = 0.0;
    if (!material)
        return info;

    const FUNARGS &args = material->oargs;
    switch (material->otype) {
    case MAT_MIRROR:
    case MAT_GLASS:
    case MAT_DIELECTRIC:
    case MAT_INTERFACE:
        info.material_class = SPECULAR_MATERIAL_IDEAL;
        info.specular_fraction = 1.0;
        break;

    case MAT_PLASTIC:
    case MAT_METAL:
    case MAT_TRANS:
        if (args.nfargs < 5) {
            info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
            break;
        }
        info.specular_fraction = args.farg[3];
        info.roughness = std::max(0.0, static_cast<double>(args.farg[4]));
        if (info.specular_fraction > FTINY)
            info.material_class = info.roughness > FTINY ?
                SPECULAR_MATERIAL_ROUGH : SPECULAR_MATERIAL_IDEAL;
        break;

    case MAT_PLASTIC2:
    case MAT_METAL2:
    case MAT_TRANS2:
        if (args.nfargs < 6) {
            info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
            break;
        }
        info.specular_fraction = args.farg[3];
        info.roughness = std::max(
            std::max(0.0, static_cast<double>(args.farg[4])),
            std::max(0.0, static_cast<double>(args.farg[5])));
        if (info.specular_fraction > FTINY)
            info.material_class = info.roughness > FTINY ?
                SPECULAR_MATERIAL_ROUGH : SPECULAR_MATERIAL_IDEAL;
        break;

    case MAT_ASHIKHMIN:
        if (args.nfargs < 8) {
            info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
            break;
        }
        info.specular_fraction = maximum3(
            args.farg[3], args.farg[4], args.farg[5]);
        if (info.specular_fraction > FTINY) {
            const double u_power = std::max(
                0.0, static_cast<double>(args.farg[6]));
            const double v_power = std::max(
                0.0, static_cast<double>(args.farg[7]));
            info.roughness = std::max(
                std::sqrt(2.0/(u_power+2.0)),
                std::sqrt(2.0/(v_power+2.0)));
            info.material_class = info.roughness > FTINY ?
                SPECULAR_MATERIAL_ROUGH : SPECULAR_MATERIAL_IDEAL;
        }
        break;

    case MAT_BSDF:
    case MAT_ABSDF:
        info.material_class = SPECULAR_MATERIAL_EXCLUDED;
        break;

    case MAT_PFUNC:
    case MAT_MFUNC:
    case MAT_PDATA:
    case MAT_MDATA:
        if (args.nfargs >= 4 && args.farg[3] > FTINY) {
            info.specular_fraction = args.farg[3];
            info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
        }
        break;

    case MAT_TFUNC:
    case MAT_TDATA:
        if (args.nfargs >= 4 && args.farg[3] > FTINY) {
            info.specular_fraction = args.farg[3];
            info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
        }
        break;

    case MAT_BRTDF:
    case MAT_WGMDF:
        info.material_class = SPECULAR_MATERIAL_UNSUPPORTED;
        break;
    }
    return info;
}

} // namespace

class SpecularRcontribBackend::Impl {
public:
    Impl(int worker_count, const std::vector<std::string> &render_options,
         bool specular_only, bool integrated_path_check,
         const std::vector<std::string> &reflection_modifiers)
        : worker_count_(worker_count),
          previous_direct_specular_only_(direct_specular_only),
          previous_spawn_check_(ray_spawn_check),
          integrated_path_check_(integrated_path_check)
    {
        initfunc();
        calcontext(RCCONTEXT);
        set_rcontrib_defaults();
        apply_render_options(render_options);
        direct_specular_only = specular_only ? 1 : 0;
        if (integrated_path_check) {
            path_reflection_modifiers.insert(reflection_modifiers.begin(),
                                             reflection_modifiers.end());
            ray_spawn_check = &check_specular_path_spawn;
        }
        manager_.SetFlag(RCcontrib, true);
        manager_.SetTargetOnlyOutput(true);
#ifdef _WIN32
        // Each Windows renderer is serial. The pool distributes targeted
        // rays across independent renderers, including this process.
        if (worker_count_ > 1)
            pool_.reset(new SpecularWindowsPool(worker_count_, render_options,
                                                specular_only, integrated_path_check));
        worker_count_ = 1;
#endif
        manager_.cdsF = &anonymous_data_share;
        manager_.outOp = RCOforce;
    }

    ~Impl()
    {
        manager_.Cleanup(true);
        direct_specular_only = previous_direct_specular_only_;
        ray_spawn_check = previous_spawn_check_;
        prune_terminal_rough = false;
        path_reflection_modifiers.clear();
    }

#ifdef _WIN32
    std::size_t peak_workers() const { return pool_ ? pool_->size() : 1; }
#endif

    void load_scene(const std::string &octree)
    {
#ifdef _WIN32
        if (pool_) pool_->load(octree);
        const int sampling = rand_samp;
        rand_samp = 0; // matching source frames in all scene copies
#endif
        if (!manager_.LoadOctree(octree.c_str()))
            throw std::runtime_error("cannot load octree '" + octree + "'");
#ifdef _WIN32
        rand_samp = sampling;
        if (sampling) initurand(0);
#endif
        build_source_map();
        simple_solar_scene_ = integrated_path_check_ && simple_solar_scene();
    }

    std::vector<SpecularMaterialInfo> inspect_specular_materials() const
    {
        std::map<std::string, SpecularMaterialInfo> materials;
        for (OBJECT index = 0; index < nobjects; ++index) {
            const OBJREC *object = objptr(index);
            if (!object || !ismaterial(object->otype) || !object->oname)
                continue;
            const SpecularMaterialInfo info = inspect_material(object);
            if (info.material_class != SPECULAR_MATERIAL_NONE)
                materials[info.name] = info;
        }
        std::vector<SpecularMaterialInfo> result;
        result.reserve(materials.size());
        for (std::map<std::string, SpecularMaterialInfo>::const_iterator it =
                materials.begin(); it != materials.end(); ++it)
            result.push_back(it->second);
        return result;
    }

    void set_reflection_modifiers(
        const std::vector<std::string> &reflection_modifiers)
    {
        if (!integrated_path_check_)
            throw std::runtime_error(
                "cannot update reflection modifiers without integrated path checking");
        path_reflection_modifiers.clear();
        path_reflection_modifiers.insert(reflection_modifiers.begin(),
                                         reflection_modifiers.end());
    }

    std::vector<float> trace(
        const std::vector<std::string> &modifiers,
        const std::vector<SpecularContribRay> &rays)
    {
        if (rays.empty())
            return std::vector<float>();
        if (modifiers.empty())
            throw std::runtime_error(
                "built-in rcontrib trace has no solar modifiers");

#ifdef _WIN32
        if (pool_) {
            const std::vector<std::string> reflections(
                path_reflection_modifiers.begin(), path_reflection_modifiers.end());
            return pool_->trace(modifiers, reflections, rays,
                [&](const std::vector<SpecularContribRay> &part) {
                    return trace_local(modifiers, part);
                });
        }
#endif
        return trace_local(modifiers, rays);
    }

    std::vector<float> trace_local(
        const std::vector<std::string> &modifiers,
        const std::vector<SpecularContribRay> &rays)
    {
        std::vector<int> target_sources(modifiers.size(), -1);
        for (std::size_t i = 0; i < modifiers.size(); ++i) {
            const std::map<std::string, int>::const_iterator found =
                source_by_modifier_.find(modifiers[i]);
            if (found == source_by_modifier_.end())
                throw std::runtime_error("solar modifier '" + modifiers[i] +
                    "' does not identify a distant source in the octree");
            if (found->second < 0)
                throw std::runtime_error("solar modifier '" + modifiers[i] +
                    "' identifies more than one source in the octree");
            target_sources[i] = found->second;
        }

        manager_.ClearModifiers();
        manager_.xres = 0;
        manager_.yres = static_cast<int>(rays.size());
        manager_.accum = 1;
        if (!manager_.SetDataFormat('f'))
            throw std::runtime_error(
                "cannot select float output for built-in rcontrib");

        const char output_name[] = "specularcontrast-memory";
        for (std::size_t i = 0; i < modifiers.size(); ++i)
            if (!manager_.AddModifier(
                    modifiers[i].c_str(), output_name, NULL, NULL, 1))
                throw std::runtime_error(
                    "cannot add solar modifier '" + modifiers[i] + "'");

        if (manager_.PrepOutput() < 0)
            throw std::runtime_error(
                "cannot prepare built-in rcontrib output");
        int workers = worker_count_;
#ifndef _WIN32
        using Manager = RcontribSimulManager;
        const std::size_t capacity = Manager::MaxTargetRows;
        const std::size_t packets = 1 + (rays.size()-1)/capacity;
        workers = static_cast<int>(std::min<std::size_t>(workers, packets));
        Manager::TargetRay packet[Manager::MaxTargetRows];
        unsigned int pending = 0;
#endif
#ifdef _WIN32
        // Windows resets the random stream for every primary ray.
        prune_terminal_rough = simple_solar_scene_;
#else
        // A serial renderer shares its random stream with later 2R rays.
        // Only forked, exclusively 1R batches have an isolated stream.
        // ClearModifiers retires these children after each trace.
        prune_terminal_rough = simple_solar_scene_ && workers > 1 &&
            std::all_of(rays.begin(), rays.end(), [](const SpecularContribRay &r) {
                return r.reflection_orders == 1u;
            });
#endif
        if (manager_.SetThreadCount(workers) != workers)
            throw std::runtime_error(
                "cannot start requested built-in rcontrib workers");

        for (std::size_t i = 0; i < rays.size(); ++i) {
            if (rays[i].target_modifier >= target_sources.size())
                throw std::runtime_error(
                    "built-in ray has an invalid target solar modifier");
            const int target = target_sources[rays[i].target_modifier];
            const unsigned int orders = integrated_path_check_ ?
                rays[i].reflection_orders : 0u;
#ifdef _WIN32
            FVECT origin_direction[2];
#else
            Manager::TargetRay &row = packet[pending];
            row.source = target;
            row.orders = orders;
            FVECT *origin_direction = row.originDirection;
#endif
            for (int component = 0; component < 3; ++component) {
                origin_direction[0][component] = static_cast<float>(
                    rays[i].origin[component]);
                origin_direction[1][component] = static_cast<float>(
                    rays[i].direction[component]);
            }
#ifdef _WIN32
            // Preserve the global unique-ray index when a block moves
            // between workers. A source-specific seed separates batches.
            samplendx = rays[i].sample_index;
            srandom(rays[i].sample_index + 2654435761u *
                    (1u + unsigned(target_sources[rays[i].target_modifier])));
#else
            if (workers > 1) {
                if (++pending == capacity || i+1 == rays.size()) {
                    if (!manager_.ComputeTargetRows(packet, pending))
                        throw std::runtime_error("cannot dispatch specular ray batch");
                    pending = 0;
                }
                continue;
            }
#endif
            if (manager_.ComputeRecordTarget(origin_direction, target, orders) != 1)
                throw std::runtime_error(
                    "built-in rcontrib failed to trace a targeted ray");
        }
        if (!manager_.FlushQueue() ||
                manager_.GetRowFinished() != static_cast<int>(rays.size()))
            throw std::runtime_error(
                "built-in rcontrib did not finish all targeted rays");

        RcontribOutput *output = const_cast<RcontribOutput *>(
            manager_.GetOutput());
        if (!output || output->Next())
            throw std::runtime_error(
                "unexpected built-in rcontrib output layout");

        if (output->rowBytes != 3*sizeof(float))
            throw std::runtime_error(
                "unexpected built-in rcontrib row size");
        std::vector<float> values(3*rays.size(), 0.0f);
        for (std::size_t row = 0; row < rays.size(); ++row) {
            const float *source_values = static_cast<const float *>(
                output->GetRow(static_cast<int>(row)));
            if (!source_values)
                throw std::runtime_error(
                    "cannot read built-in rcontrib output row");
            std::memcpy(values.data()+3*row,
                        source_values, 3*sizeof(float));
        }
        output->DoneRow();
        manager_.ClearModifiers();
        return values;
    }

private:
    void build_source_map()
    {
        source_by_modifier_.clear();
        for (int source_index = 0; source_index < nsources; ++source_index) {
            if (source[source_index].sflags & SVIRTUAL ||
                    !source[source_index].so)
                continue;
            OBJREC *material = findmaterial(source[source_index].so);
            if (!material || !material->oname)
                continue;
            const std::string name(material->oname);
            const std::map<std::string, int>::iterator existing =
                source_by_modifier_.find(name);
            if (existing == source_by_modifier_.end())
                source_by_modifier_[name] = source_index;
            else
                existing->second = -1;
        }
    }

    int worker_count_;
    int previous_direct_specular_only_;
    int (*previous_spawn_check_)(RAY *, const RAY *);
    bool integrated_path_check_;
    bool simple_solar_scene_ = false;
    std::map<std::string, int> source_by_modifier_;
    RcontribSimulManager manager_;
#ifdef _WIN32
    std::unique_ptr<SpecularWindowsPool> pool_;
#endif
};

SpecularRcontribBackend::SpecularRcontribBackend(
    int worker_count, const std::vector<std::string> &render_options,
    bool specular_only, bool integrated_path_check,
    const std::vector<std::string> &reflection_modifiers)
    : impl_(new Impl(worker_count, render_options, specular_only,
                     integrated_path_check, reflection_modifiers))
{
}

SpecularRcontribBackend::~SpecularRcontribBackend()
{
}

#ifdef _WIN32
std::size_t SpecularRcontribBackend::peak_workers() const
{
    return impl_->peak_workers();
}
#endif

void SpecularRcontribBackend::load_scene(const std::string &octree)
{
    impl_->load_scene(octree);
}

std::vector<SpecularMaterialInfo>
SpecularRcontribBackend::inspect_specular_materials() const
{
    return impl_->inspect_specular_materials();
}

void SpecularRcontribBackend::set_reflection_modifiers(
    const std::vector<std::string> &reflection_modifiers)
{
    impl_->set_reflection_modifiers(reflection_modifiers);
}

std::vector<float> SpecularRcontribBackend::trace(
    const std::vector<std::string> &modifiers,
    const std::vector<SpecularContribRay> &rays)
{
    return impl_->trace(modifiers, rays);
}

extern "C" void quit(int code)
{
    std::exit(code);
}

extern "C" void eputs(const char *message)
{
    std::fputs(message, stderr);
}

extern "C" void wputs(const char *message)
{
    const int saved_errno = errno;
    if (erract[WARNING].pf != NULL)
        std::fputs(message, stderr);
    errno = saved_errno;
}
