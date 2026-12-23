#include "direct_lobe_backend.h"

#include "RcontribSimulManager.h"
#include "face.h"
#include "func.h"
#include "otspecial.h"
#include "otypes.h"
#include "ray.h"
#include "random.h"
#include "rterror.h"
#include "rtotypes.h"
#include "source.h"
#include "standard.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace {

// Read diagnostic switches once per process, outside the ray and sample loops.
const bool debug_spawns = std::getenv("DIRECTLOBE_DEBUG_SPAWNS") != nullptr;
const bool debug_paths = std::getenv("DIRECTLOBE_DEBUG_PATHS") != nullptr;

const unsigned int kDirectLobeEvent = 6u;
const unsigned int kExcludedMirror = 1u << 31;
bool filter_window_mirrors = false;
std::set<std::string> window_mirrors;

struct DirectLobeFilterContext {
    DirectLobeTraceMode mode;
};

void append_path_event(RAY *ray, unsigned int event)
{
    if (ray->rpath_event_count < 2*sizeof(ray->rpath_signature))
        ray->rpath_signature |= (event & 0xfu) <<
            (4*ray->rpath_event_count);
    if (ray->rpath_event_count != static_cast<unsigned short>(~0u))
        ray->rpath_event_count++;
    switch (event) {
    case RPE_MIRROR:
        if (ray->rpath_mirror_count != static_cast<unsigned short>(~0u))
            ray->rpath_mirror_count++;
        break;
    case RPE_BSDF_REFL:
    case RPE_BSDF_TRANS:
        if (ray->rpath_bsdf_count != static_cast<unsigned short>(~0u))
            ray->rpath_bsdf_count++;
        break;
    case RPE_OTHER_SPEC:
    case kDirectLobeEvent:
        if (ray->rpath_other_count != static_cast<unsigned short>(~0u))
            ray->rpath_other_count++;
        break;
    case RPE_DIFFUSE:
        if (ray->rpath_diffuse_count != static_cast<unsigned short>(~0u))
            ray->rpath_diffuse_count++;
        break;
    }
}

void mark_redirect(RAY *ray)
{
    if (ray->rpath_redirect_count != static_cast<unsigned short>(~0u))
        ray->rpath_redirect_count++;
}

int classify_direct_lobe_spawn(RAY *ray, const RAY *parent)
{
    if (!ray || !parent || !parent->ro)
        return 1;
    OBJREC *material = findmaterial(parent->ro);
    if (!material)
        return 1;
    const int rtype = ray->rtype;
    if (debug_spawns)
        std::fprintf(stderr,
            "directlobe spawn: rtype=%o primitive=%s modifier=%s "
            "material=%s\n",
            rtype,
            parent->ro->oname ? parent->ro->oname : "(unnamed)",
            material->oname ? material->oname : "(unnamed)",
            ofun[material->otype].funame);
    if (rtype & AMBIENT) {
        mark_redirect(ray);
        append_path_event(ray, RPE_DIFFUSE);
        return 1;
    }
    if ((material->otype == MAT_BSDF || material->otype == MAT_ABSDF) &&
            (rtype & (RSHADOW|TSHADOW|REFLECTED|REFRACTED|
                      RSPECULAR|TSPECULAR))) {
        if ((rtype & RAYREFL) || !(rtype & TRANS))
            mark_redirect(ray);
        append_path_event(ray, rtype & RAYREFL ?
                          RPE_BSDF_REFL : RPE_BSDF_TRANS);
        return 1;
    }
    /* Every reflected branch belongs to specularcontrast, independent of
     * whether Radiance represents it as mirror, metal, plastic, dielectric,
     * or another reflective material. */
    if (rtype & RAYREFL) {
        if (filter_window_mirrors &&
                (!material->oname || !window_mirrors.count(material->oname)))
            ray->rpath_depth |= kExcludedMirror;
        mark_redirect(ray);
        append_path_event(ray, RPE_MIRROR);
        return 1;
    }
    /* Thin glass is straight unless a texture perturbs its normal.  The
     * transmitted child direction is assigned after rayorigin(), so mirror
     * glass.c's parent-state test rather than comparing child directions. */
    if (material->otype == MAT_GLASS && (rtype & (TRANS|TSHADOW))) {
        const bool textured = DOT(parent->pert, parent->pert) >
            FTINY*FTINY;
        const double refractive_index = material->oargs.nfargs == 4 ?
            material->oargs.farg[3] : 1.52;
        if (textured && std::fabs(refractive_index-1.0) > 1.0e-7 &&
                !(parent->crtype & (SHADOW|AMBIENT)) &&
                !usesPhongSmoothing(parent->ro)) {
            mark_redirect(ray);
            append_path_event(ray, kDirectLobeEvent);
        }
        return 1;
    }
    if (material->otype == MAT_TRANS && material->oargs.nfargs >= 7 &&
            material->oargs.farg[4] > 1.0e-7 &&
            material->oargs.farg[5] > 1.0e-7 &&
            material->oargs.farg[6] > 1.0e-7 &&
            (rtype & (TRANS|TSHADOW|REFRACTED|TSPECULAR))) {
        mark_redirect(ray);
        append_path_event(ray, kDirectLobeEvent);
        return 1;
    }
    if (material->otype == MAT_TRANS2 && material->oargs.nfargs >= 8 &&
            material->oargs.farg[4] > 1.0e-7 &&
            material->oargs.farg[5] > 1.0e-7 &&
            material->oargs.farg[6] > 1.0e-7 &&
            material->oargs.farg[7] > 1.0e-7 &&
            (rtype & (TRANS|TSHADOW|REFRACTED|TSPECULAR))) {
        mark_redirect(ray);
        append_path_event(ray, kDirectLobeEvent);
        return 1;
    }
    if ((material->otype == MAT_DIELECTRIC ||
            material->otype == MAT_INTERFACE) &&
            (rtype & REFRACTED)) {
        mark_redirect(ray);
        append_path_event(ray, kDirectLobeEvent);
        return 1;
    }
    if ((material->otype == MAT_DIRECT1 ||
            material->otype == MAT_DIRECT2) &&
            (rtype & (TRANS|TSHADOW|REFRACTED|TSPECULAR))) {
        mark_redirect(ray);
        append_path_event(ray, kDirectLobeEvent);
        return 1;
    }
    /* Other transmission families are not inferred from an uninitialized
     * child direction.  Radiance materials commonly assign rdir only after
     * rayorigin() invokes this callback. */
    return 1;
}

int accept_solar_terminal(const RAY *ray, void *data)
{
    const DirectLobeFilterContext *context =
        static_cast<const DirectLobeFilterContext *>(data);
    if (ray && debug_paths)
        std::fprintf(stderr,
            "directlobe path: rlvl=%d rtype=%o crtype=%o events=%u "
            "signature=0x%llx redirect=%u mirror=%u bsdf=%u "
            "other=%u diffuse=%u\n",
            ray->rlvl, ray->rtype, ray->crtype,
            static_cast<unsigned int>(ray->rpath_event_count),
            static_cast<unsigned long long>(ray->rpath_signature),
            static_cast<unsigned int>(ray->rpath_redirect_count),
            static_cast<unsigned int>(ray->rpath_mirror_count),
            static_cast<unsigned int>(ray->rpath_bsdf_count),
            static_cast<unsigned int>(ray->rpath_other_count),
            static_cast<unsigned int>(ray->rpath_diffuse_count));
    if (!ray || !context || ray->rpath_diffuse_count)
        return 0;
    if (context->mode == DLT_STRAIGHT_SUN)
        return ray->rpath_redirect_count == 0;
    if (context->mode == DLT_WINDOW_REPLACEMENT)
        return !ray->rpath_bsdf_count && !(ray->rpath_depth & kExcludedMirror) &&
               ray->rpath_mirror_count <= 2;
    /* Keep this partition disjoint from specularcontrast and
     * ttsuncontrast.  Mixed mirror/lobe paths require a dedicated matched
     * replacement term and are not included here. */
    return !ray->rpath_mirror_count && !ray->rpath_bsdf_count &&
           ray->rpath_other_count > 0 &&
           ray->rpath_redirect_count > 0;
}

RdataShare *anonymous_data_share(const char *, RCOutputOp, size_t size)
{
    return new RdataShareMap(NULL, RDSread | RDSwrite | RDSextend, size);
}

// Radiance trace callbacks are process-global. Install this collector only
// for the physical disk pass and restore all state before evaluating lobes.
struct SharedSunState;
SharedSunState *collector = nullptr;
struct SharedSunState {
    int target = -1;
    bool hit = false;
    double rgb[3];
    decltype(::trace) saved_trace = ::trace;
    decltype(samplendx) saved_index = samplendx;
    int saved_direct = direct_specular_only;
#ifdef _WIN32
    unsigned long long saved_random = randstate();
#else
    unsigned short saved_random[3];
#endif
    SharedSunState() {
#ifndef _WIN32
        unsigned short start[3] = {};
        std::memcpy(saved_random, seed48(start), sizeof(saved_random));
#endif
        direct_specular_only = 0;
        collector = this;
        ::trace = collect;
    }
    ~SharedSunState() {
        ::trace = saved_trace;
        collector = nullptr;
        direct_specular_only = saved_direct;
        samplendx = saved_index;
#ifdef _WIN32
        setrandstate(saved_random);
#else
        seed48(saved_random);
#endif
    }
    static void collect(RAY *r) {
        // Match the straight physical source partition of RctCall.
        if (r->rsrc < 0 || r->rsrc != collector->target || r->ro != source[r->rsrc].so ||
                r->rpath_redirect_count || r->rpath_diffuse_count)
            return;
        if (r->rcol[0]*r->rcoef[0] <= FTINY && r->rcol[1]*r->rcoef[1] <= FTINY &&
                r->rcol[2]*r->rcoef[2] <= FTINY) return;
        SCOLOR coeff;
        raycontrib(coeff, r, PRIMARY);
        if (!collector->hit)
            std::fill_n(collector->rgb, 3, 0.);
        for (int j = 0; j < 3; ++j)
            collector->rgb[j] += coeff[j] * r->rcol[j];
        collector->hit = true;
    }
};

// Experimental acceleration for the physical disk only. Classify the
// entire ray bundle, including the small offsets used for the rim checks.
// A finite set of probe directions cannot exclude a narrow slit or mullion.
struct DiskVisibility {
    enum Route { Trace, Blocked, Open, Glass };
    struct Surface {
        FACE *face;
        OBJREC *polygon;
        bool glass;
        FVECT center;
        double radius;
        double warp;
    };
    std::vector<Surface> faces;
    bool enabled = false;
    bool blocked_only = false;

    DiskVisibility() {
        const char *mode = std::getenv("EIGCM_DISK_VISIBILITY");
        if (!mode || (std::strcmp(mode,"1") && std::strcmp(mode,"blocked")))
            return;
        blocked_only = !std::strcmp(mode,"blocked");
        if (!backvis || !directvis || do_irrad || NCSAMP != 3 ||
                dstrsrc < 0. || dstrsrc > 1. ||
                cextinction[0] || cextinction[1] || cextinction[2])
            return;
        for (OBJECT i = 0; i < nobjects; ++i) {
            OBJREC *obj = objptr(i);
            if (ismodifier(obj->otype) || obj->otype == OBJ_SOURCE) continue;
            if (obj->otype != OBJ_FACE || obj->omod == OVOID) return;
            OBJREC *mat = objptr(obj->omod);
            if (mat->otype == MOD_ALIAS && !mat->oargs.nsargs && mat->omod != OVOID)
                mat = objptr(mat->omod);
            if (!mat || mat->omod != OVOID) return;
            if (mat->otype == MAT_GLASS) {
                const auto &a = mat->oargs;
                if (a.nfargs != 3 || a.farg[0] < .01 || a.farg[0] > 1. ||
                        a.farg[0] != a.farg[1] || a.farg[0] != a.farg[2]) return;
            } else if (mat->otype != MAT_PLASTIC && mat->otype != MAT_METAL)
                return;
            FACE *f = getface(obj);
            if (!(f->area > 0.)) return;
            Surface s = {f, obj, mat->otype == MAT_GLASS, {}, 0., 0.};
            for (int k = 0; k < f->nv; ++k) {
                const auto p = VERTEX(f,k);
                // inface() drops the dominant axis. Bound both the raw
                // vertices and their projection onto the intersection plane.
                s.warp = std::max(s.warp, std::fabs(
                    (DOT(p,f->norm)-f->offset)/f->norm[f->ax]));
                for (int j = 0; j < 3; ++j) s.center[j] += p[j]/f->nv;
            }
            for (int k = 0; k < f->nv; ++k)
                s.radius = std::max(s.radius, std::sqrt(dist2(s.center, VERTEX(f,k))));
            s.radius += s.warp;
            faces.push_back(s);
        }
        enabled = true;
    }

    // Use the same two coordinates as inface(). Bound the whole footprint
    // by a circle and reject uncertainty at ANY polygon edge, including
    // interior cutouts and edges wholly inside the solar image.
    static bool touches_edge(FACE *f, const FVECT p, double margin) {
        const int x = (f->ax+1)%3, y = (x+1)%3;
        const auto *a = VERTEX(f,f->nv-1);
        for (int i = 0; i < f->nv; ++i) {
            const auto *b = VERTEX(f,i);
            const double dx = b[x]-a[x], dy = b[y]-a[y];
            const double u = p[x]-a[x], v = p[y]-a[y];
            const double len2 = dx*dx + dy*dy;
            const double t = len2 > 0. ?
                std::max(0., std::min(1., (u*dx+v*dy)/len2)) : 0.;
            if ((u-t*dx)*(u-t*dx)+(v-t*dy)*(v-t*dy) <= margin*margin)
                return true;
            a = b;
        }
        return false;
    }

    Route classify(const SRCREC &sun, const FVECT eye, double eye_offset,
                   const Surface *&pane) const {
        if (!enabled || (sun.sflags & (SVIRTUAL|SSPOT|SFLAT)) ||
                sun.so->otype != OBJ_SOURCE || sun.so->omod == OVOID ||
                !(sun.ss2 > 0. && sun.ss2 < .001)) return Trace;
        const OBJREC *m = objptr(sun.so->omod);
        if (m->otype != MAT_LIGHT || m->omod != OVOID || m->oargs.nfargs != 3 ||
                m->oargs.farg[0] < 1. || m->oargs.farg[1] < 1. ||
                m->oargs.farg[2] < 1.) return Trace;
        const auto d = sun.sloc;
        // The untrimmed sampling square has half-width sqrt(ss2)/2.
        // Its corners are sqrt(pi/2) radii from the axis. The circular
        // mapping stays within one radius. Also cover the shifted rim.
        const double delta = 1.30*std::sqrt(sun.ss2/PI) + FTINY;
        const double shift = eye_offset + FTINY, guard = 2.*std::sqrt(FTINY);
        bool uncertain = false;
        for (const Surface &s : faces) {
            FVECT rel;
            VSUB(rel,s.center,eye);
            const double along = DOT(rel,d);
            if (along < -s.radius-shift-guard) continue;
            const double reach = std::sqrt(DOT(rel,rel)) + s.radius + shift + guard;
            const double wide = s.radius + shift + guard + delta*reach;
            if (DOT(rel,rel)-along*along > wide*wide) continue;
            FACE *f = s.face;
            const double den = DOT(d,f->norm), h = f->offset-DOT(eye,f->norm);
            if (std::fabs(h) > shift + reach*(std::fabs(den)+delta)) continue;
            if (std::fabs(den) <= delta+FTINY || std::fabs(h) < shift+2*FTINY) {
                uncertain = true;
                continue;
            }
            const double t = h/den;
            if (t <= 0.) continue;
            FVECT p;
            VSUM(p,eye,d,t);
            // Projecting a displaced ray onto the plane amplifies the
            // displacement at depth t by at most 1 / min(|n dot ray|).
            const double margin = guard + (shift + delta*t)/(std::fabs(den)-delta);
            if (touches_edge(f,p,margin)) {
                uncertain = true;
                continue;
            }
            if (!inface(p,f)) continue;
            if (s.warp > 2*FTINY) {
                uncertain = true;
                continue;
            }
            // Every supported surface either blocks or transmits straight
            // through. A full opaque cover therefore suffices at any depth.
            if (!s.glass) return Blocked;
            if (pane || std::fabs(den) < .05) uncertain = true;
            pane = &s;
        }
        return (uncertain || blocked_only) ? Trace : (pane ? Glass : Open);
    }

    // Reuse the actual Radiance shaders and collector. Only the two
    // octree traversals (eye to pane and pane to sun) are bypassed.
    static void distant(RAY *r) {
        if (sourcehit(r)) {
            rayshade(r, r->ro->omod);
            SharedSunState::collect(r);
        }
    }

    static void through_glass(RAY &r, const Surface &pane) {
        r.ro = pane.polygon;
        VCOPY(r.ron,pane.face->norm);
        r.rod = -DOT(r.rdir,r.ron);
        r.rot = (DOT(r.rorg,r.ron)-pane.face->offset)/r.rod;
        VSUM(r.rop,r.rorg,r.rdir,r.rot);
        r.revf = distant;
        raycont(&r);
    }
};

void set_rcontrib_defaults()
{
    do_irrad = 0;
    rand_samp = 1;
    dstrsrc = 1.0;
    shadthresh = 0.0;
    shadcert = 1.0;
    /* Match the explicit annual-sun calculation used for Ev.  Higher relay
     * depths generate a combinatorial set of mirror virtual sources for each
     * hourly sun and also change the physical path family being replaced. */
    directrelay = 1;
    vspretest = 0;
    directvis = 1;
    srcsizerat = 0.2;
    specthresh = 0.02;
    specjitter = 1.0;
    backvis = 1;
    maxdepth = -4;
    minweight = 1.0e-7;
    ambacc = 0.0;
    ambres = 256;
    ambdiv = 350;
    ambssamp = 0;
    ambounce = 0;
}

void apply_render_options(const std::vector<std::string> &options)
{
    std::vector<char *> arguments;
    arguments.reserve(options.size());
    for (std::size_t i = 0; i < options.size(); ++i)
        arguments.push_back(const_cast<char *>(options[i].c_str()));

    for (std::size_t i = 0; i < arguments.size();) {
        const int consumed = getrenderopt(
            static_cast<int>(arguments.size()-i), arguments.data()+i);
        if (consumed < 0)
            throw std::runtime_error(
                "unsupported built-in Radiance option '" + options[i] + "'");
        i += static_cast<std::size_t>(consumed+1);
    }
    ambounce = 0;
    ambacc = 0.0;
    ambssamp = 0;
    shadthresh = 0.0;
}

} // namespace

class DirectLobeBackend::Impl {
public:
    Impl(int worker_count, int accumulation,
         const std::vector<std::string> &render_options)
        : worker_count_(worker_count), accumulation_(accumulation),
          filter_context_{DLT_DIRECT_LOBE},
          previous_direct_specular_only_(direct_specular_only),
          previous_spawn_check_(ray_spawn_check)
    {
        initfunc();
        calcontext(RCCONTEXT);
        set_rcontrib_defaults();
        apply_render_options(render_options);

        /* This backend supplies two disjoint partitions: zero-redirect direct
         * sun and paths containing ordinary direction-changing transmission
         * or refraction. Pure mirror paths belong to specularcontrast and XML
         * BSDF peaks to ttsuncontrast. */
        direct_specular_only = 1;
        if (ray_spawn_check && ray_spawn_check != &classify_direct_lobe_spawn)
            throw std::runtime_error("Radiance ray-spawn filter is already set");
        ray_spawn_check = &classify_direct_lobe_spawn;

        manager_.SetFlag(RCcontrib, true);
        manager_.SetTargetOnlyOutput(true);
        manager_.SetRayFilter(&accept_solar_terminal, &filter_context_);
#ifdef _WIN32
        worker_count_ = 1;
#endif
        manager_.cdsF = &anonymous_data_share;
        manager_.outOp = RCOforce;
    }

    ~Impl()
    {
        manager_.Cleanup(true);
        filter_window_mirrors = false;
        window_mirrors.clear();
        direct_specular_only = previous_direct_specular_only_;
        ray_spawn_check = previous_spawn_check_;
    }

    void set_window_mirrors(const std::vector<std::string> &materials)
    {
        window_mirrors.clear();
        window_mirrors.insert(materials.begin(), materials.end());
        filter_window_mirrors = true;
    }

    void load_scene(const std::string &octree)
    {
        if (!manager_.LoadOctree(octree.c_str()))
            throw std::runtime_error("cannot load octree '" + octree + "'");
        build_source_map();
    }

    std::vector<float> trace(const std::vector<std::string> &modifiers,
                             const std::vector<DirectLobeRay> &rays,
                             DirectLobeTraceMode mode)
    {
        if (rays.empty())
            return std::vector<float>();
        if (modifiers.empty())
            throw std::runtime_error("direct-lobe trace has no solar sources");

        std::vector<unsigned char> used(modifiers.size(), 0);
        for (std::size_t i = 0; i < rays.size(); ++i) {
            if (rays[i].target_modifier >= modifiers.size())
                throw std::runtime_error("invalid targeted solar modifier");
            used[rays[i].target_modifier] = 1;
        }
        std::vector<int> target_sources(modifiers.size(), -1);
        for (std::size_t i = 0; i < modifiers.size(); ++i) {
            if (!used[i])
                continue;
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

        filter_context_.mode = mode;
        manager_.ClearModifiers();
        manager_.xres = 0;
        manager_.yres = static_cast<int>(rays.size());
        const int sample_count = mode == DLT_STRAIGHT_SUN ?
            1 : accumulation_;
        manager_.accum = static_cast<unsigned int>(sample_count);
        if (!manager_.SetDataFormat('f'))
            throw std::runtime_error("cannot select float output");

        const char output_name[] = "directlobecontrast-memory";
        for (std::size_t i = 0; i < modifiers.size(); ++i) {
            if (!used[i])
                continue;
            if (!manager_.AddModifier(modifiers[i].c_str(), output_name,
                                      NULL, NULL, 1))
                throw std::runtime_error("cannot add solar modifier '" +
                                         modifiers[i] + "'");
        }
        if (manager_.PrepOutput() < 0)
            throw std::runtime_error("cannot prepare direct-lobe output");
        if (manager_.SetThreadCount(worker_count_) != worker_count_)
            throw std::runtime_error("cannot start requested Radiance workers");

        std::unique_ptr<FVECT[]> bundle(new FVECT[2*static_cast<std::size_t>(sample_count)]);
        for (std::size_t i = 0; i < rays.size(); ++i) {
            if (rays[i].target_modifier >= target_sources.size())
                throw std::runtime_error("invalid targeted solar modifier");
            for (int sample = 0; sample < sample_count; ++sample)
                for (int component = 0; component < 3; ++component) {
                    bundle[2*sample][component] =
                        static_cast<float>(rays[i].origin[component]);
                    bundle[2*sample+1][component] =
                        static_cast<float>(rays[i].direction[component]);
                }
            if (manager_.ComputeRecordTarget(
                    bundle.get(), target_sources[rays[i].target_modifier],
                    0u) != sample_count)
                throw std::runtime_error("built-in Radiance trace failed");
        }
        if (!manager_.FlushQueue() ||
                manager_.GetRowFinished() != static_cast<int>(rays.size()))
            throw std::runtime_error("built-in Radiance trace did not finish");

        RcontribOutput *output = const_cast<RcontribOutput *>(
            manager_.GetOutput());
        if (!output || output->Next() || output->rowBytes != 3*sizeof(float))
            throw std::runtime_error("unexpected direct-lobe output layout");

        std::vector<float> values(3*rays.size(), 0.0f);
        for (std::size_t row = 0; row < rays.size(); ++row) {
            const float *source_values = static_cast<const float *>(
                output->GetRow(static_cast<int>(row)));
            if (!source_values)
                throw std::runtime_error("cannot read direct-lobe output row");
            std::memcpy(values.data()+3*row, source_values, 3*sizeof(float));
        }
        output->DoneRow();
        manager_.ClearModifiers();
        return values;
    }

    // Work units are (eye position, physical solar source), never view rows.
    // The parent process supplies disjoint output cells to each worker.
    void trace_shared_sun(const std::vector<std::string> &modifiers,
        const std::vector<DirectLobeSensor> &sensors, const SunOrigins &origins,
        int samples, int slot, int workers, float *flux, float *visible)
    {
        SharedSunState state;
        DiskVisibility disk;
        unsigned counts[4] = {};
        const size_t times = modifiers.size();
        std::vector<int> sources(times, -1);
        for (size_t t = 0; t < times; ++t) {
            const auto found = source_by_modifier_.find(modifiers[t]);
            // Zero-radiance suns may be absent from the octree's source list.
            if (found == source_by_modifier_.end()) continue;
            const int sn = found->second;
            if (sn < 0 || !(source[sn].sflags & SDISTANT))
                throw std::runtime_error("ambiguous or non-distant solar source: " + modifiers[t]);
            sources[t] = sn;
        }
        struct Sum { double rgb[3]; double hits; };
        std::vector<Sum> sums;
        for (size_t task = slot; task < origins.size()*times; task += workers) {
            const size_t t = task % times;
            const auto &rows = origins[task / times];
            const int sn = sources[t];
            if (sn < 0) continue;
            // A disk crossing a view boundary still contributes to illuminance.
            const SRCREC &sun = source[sn];
            const double radius = std::sqrt(sun.ss2 / PI);
            bool in_front = false;
            for (size_t v : rows)
                if (DOT(sensors[v].direction, sun.sloc) >= -radius) {
                    in_front = true;
                    break;
                }
            if (!in_front || (sun.sflags & SSKIP)) continue;
            sums.assign(rows.size(), Sum{});
            RAY eye = {}, shadow = {};
            rayorigin(&eye, PRIMARY, nullptr, nullptr);
            eye.rot = eye.rxt = 0.;
            const auto &origin = sensors[rows.front()].origin;
            const double eye_offset = 1.e-4; // RtraceSimulManager::rayirrad
            for (int j = 0; j < 3; ++j) {
                eye.rop[j] = eye.rorg[j] = static_cast<float>(origin[j]);
                if (rows.size() == 1)
                    eye.rop[j] += eye_offset*sensors[rows.front()].direction[j];
            }

            const DiskVisibility::Surface *pane = nullptr;
            const auto route = disk.classify(sun, eye.rorg, eye_offset, pane);
            ++counts[route];
            if (route == DiskVisibility::Blocked) {
                for (size_t v : rows) {
                    const size_t cell = v*times + t;
                    std::fill_n(flux+3*cell, 3, 0.f);
                    visible[cell] = 0.f;
                }
                continue;
            }
            // Retain Radiance's source sampler and per-source random stream.
            const unsigned seed = 2654435761u * (static_cast<unsigned>(sn) + 1u);
            state.target = sn;
            auto sample_disk = [&](size_t first, size_t last) {
                srandom(seed);
                samplendx = seed;
                int hits = 0;
                for (int sample = 0; sample < samples; ++sample) {
                    ++samplendx;
                    SRCINDEX si;
                    inittargetsrcindex(&si, sn);
                    if (!srcray(&shadow, &eye, &si)) continue;
                    shadow.rtype = RSHADOW;
                    shadow.crtype = PRIMARY | RSHADOW;
                    state.hit = false;
                    if (route == DiskVisibility::Glass)
                        DiskVisibility::through_glass(shadow,*pane);
                    else if (route == DiskVisibility::Open)
                        DiskVisibility::distant(&shadow);
                    else
                        rayvalue(&shadow);
                    if (!state.hit) continue;
                    ++hits;
                    for (size_t i = first; i < last; ++i) {
                        const double cosine = DOT(sensors[rows[i]].direction, shadow.rdir);
                        if (cosine <= FTINY) continue;
                        const double weight = si.dom * cosine;
                        for (int j = 0; j < 3; ++j)
                            sums[i].rgb[j] += weight * state.rgb[j];
                        sums[i].hits += 1.;
                    }
                }
                return hits;
            };
            const int hits = sample_disk(0, rows.size());
            // rayirrad offsets its integration point along the sensor normal.
            // Test the shifted disk rim when the common eye sees all or none.
            // If visibility changes, re-integrate using that view's offset.
            FVECT u, v;
            getperpendicular(u, sun.sloc, 0);
            fcross(v, sun.sloc, u);
            for (size_t i = 0; rows.size() > 1 && i < rows.size(); ++i) {
                const auto &dir = sensors[rows[i]].direction;
                if (DOT(dir, sun.sloc) < -radius) continue;
                for (int j = 0; j < 3; ++j)
                    eye.rop[j] = eye.rorg[j] + eye_offset*dir[j];
                bool refine = hits > 0 && hits < samples;
                const int probes = std::min(samples, 64);
                for (int k = 0; !refine && k < probes; ++k) {
                    rayorigin(&shadow, RSHADOW, &eye, nullptr);
                    shadow.rsrc = sn;
                    const double angle = 2.*PI*k/probes;
                    const double a = radius*.999*std::cos(angle);
                    const double b = radius*.999*std::sin(angle);
                    for (int j = 0; j < 3; ++j)
                        shadow.rdir[j] = sun.sloc[j] + a*u[j] + b*v[j];
                    normalize(shadow.rdir);
                    state.hit = false;
                    rayvalue(&shadow);
                    refine = state.hit != (hits != 0);
                }
                if (refine) {
                    sums[i] = Sum{};
                    sample_disk(i, i+1);
                }
            }
            for (size_t i = 0; i < rows.size(); ++i) {
                const size_t cell = rows[i]*times + t;
                for (int j = 0; j < 3; ++j)
                    flux[3*cell+j] = static_cast<float>(sums[i].rgb[j]/samples);
                visible[cell] = static_cast<float>(sums[i].hits/samples);
            }
        }
        if (disk.enabled && workers == 1)
            std::fprintf(stderr, "disk visibility: trace=%u blocked=%u open=%u glass=%u\n",
                counts[0], counts[1], counts[2], counts[3]);
    }

    std::vector<float> trace_sun_irradiance(
        const std::vector<std::string> &modifiers,
        const std::vector<DirectLobeSensor> &sensors, int samples,
        std::vector<float> *total_irradiance,
        std::vector<float> *visible_fraction)
    {
        if (sensors.empty())
            return std::vector<float>();
        if (modifiers.empty())
            throw std::runtime_error("direct-sun trace has no solar sources");
        if (samples < 1)
            throw std::runtime_error("direct-sun sample count must be positive");

        manager_.ClearModifiers();
        if (!manager_.SetTargetOnlyOutput(false) ||
                !manager_.SetRayFilter(NULL, NULL) ||
                !manager_.SetFlag(RTimmIrrad, true))
            throw std::runtime_error("cannot select irradiance source sampling");
        direct_specular_only = 0;
        if (!manager_.SetSourceComponentOutput(true))
            throw std::runtime_error(
                "cannot select direct-source component output");
        if (!manager_.SetSourceVisibilityOutput(true))
            throw std::runtime_error(
                "cannot select direct-source visibility output");
#ifdef _WIN32
        const auto previous_state = randstate();
        const auto previous_index = samplendx;
#endif
        rand_samp = 0;
        /* Split only enough records to keep all workers occupied.  With many
         * sensors, the sensors themselves provide the parallel work; making
         * worker_count_ chunks for every sensor multiplies shared output and
         * IPC traffic without adding concurrency. */
        const int sensor_count = static_cast<int>(sensors.size());
        const int chunks = std::min(samples, std::max(1,
            (worker_count_+sensor_count-1)/sensor_count));
        std::vector<int> chunk_samples(chunks, samples/chunks);
        for (int chunk = 0; chunk < samples%chunks; ++chunk)
            ++chunk_samples[chunk];
        manager_.xres = 0;
        manager_.yres = static_cast<int>(sensors.size())*chunks;
        manager_.accum = static_cast<unsigned int>(chunk_samples[0]);
        if (!manager_.SetDataFormat('f'))
            throw std::runtime_error("cannot select float output");

        const char output_name[] = "directlobecontrast-sun-memory";
        for (std::size_t i = 0; i < modifiers.size(); ++i)
            if (!manager_.AddModifier(modifiers[i].c_str(), output_name,
                                      NULL, NULL, 1))
                throw std::runtime_error("cannot add solar modifier '"+
                                         modifiers[i]+"'");
        if (manager_.PrepOutput() < 0)
            throw std::runtime_error("cannot prepare direct-sun output");
        if (manager_.SetThreadCount(worker_count_) != worker_count_)
            throw std::runtime_error("cannot start requested Radiance workers");

        std::unique_ptr<FVECT[]> bundle(new FVECT[2*static_cast<std::size_t>(
            *std::max_element(chunk_samples.begin(), chunk_samples.end()))]);
        for (std::size_t sensor = 0; sensor < sensors.size(); ++sensor) {
#ifdef _WIN32
            // Stable per-view streams regardless of the partition or launch time.
            const unsigned long row = static_cast<unsigned long>(sensors[sensor].view_index);
            srandom(row + 1UL);
            samplendx = row * static_cast<unsigned long>(samples);
#endif
            for (int chunk = 0; chunk < chunks; ++chunk) {
                const int count = chunk_samples[chunk];
                for (int sample = 0; sample < count; ++sample)
                    for (int component = 0; component < 3; ++component) {
                        bundle[2*sample][component] = static_cast<float>(
                            sensors[sensor].origin[component]);
                        bundle[2*sample+1][component] = static_cast<float>(
                            sensors[sensor].direction[component]);
                    }
                manager_.accum = static_cast<unsigned int>(count);
                if (manager_.ComputeRecord(bundle.get()) != count)
                    throw std::runtime_error(
                        "built-in Radiance direct-sun trace failed");
            }
        }
        if (!manager_.FlushQueue() ||
                manager_.GetRowFinished() !=
                    static_cast<int>(sensors.size())*chunks)
            throw std::runtime_error(
                "built-in Radiance direct-sun trace did not finish");

        RcontribOutput *output = const_cast<RcontribOutput *>(
            manager_.GetOutput());
        const std::size_t final_row_values = 3*modifiers.size();
        const std::size_t row_values = final_row_values*3u;
        if (!output || output->Next() ||
                output->rowBytes != row_values*sizeof(float))
            throw std::runtime_error("unexpected direct-sun output layout");
        std::vector<float> values(
            final_row_values*sensors.size(), 0.0f);
        if (total_irradiance)
            total_irradiance->assign(
                final_row_values*sensors.size(), 0.0f);
        if (visible_fraction)
            visible_fraction->assign(
                modifiers.size()*sensors.size(), 0.0f);
        for (std::size_t sensor = 0; sensor < sensors.size(); ++sensor)
            for (int chunk = 0; chunk < chunks; ++chunk) {
                const int row = static_cast<int>(sensor)*chunks+chunk;
                const float *source_values = static_cast<const float *>(
                    output->GetRow(row));
                if (!source_values)
                    throw std::runtime_error(
                        "cannot read direct-sun output row");
                const double weight =
                    static_cast<double>(chunk_samples[chunk])/samples;
                for (std::size_t modifier = 0;
                        modifier < modifiers.size(); ++modifier) {
                    const std::size_t source_offset = 9u*modifier;
                    const std::size_t target_offset =
                        sensor*final_row_values+3*modifier;
                    for (int component = 0; component < 3; ++component) {
                        if (total_irradiance)
                            (*total_irradiance)[target_offset+component] +=
                                static_cast<float>(weight*
                                    source_values[
                                        source_offset+component]);
                        values[target_offset+component] +=
                            static_cast<float>(weight*
                                source_values[source_offset+3u+component]);
                    }
                    if (visible_fraction)
                        (*visible_fraction)[sensor*modifiers.size()+modifier] +=
                            static_cast<float>(weight*
                                source_values[source_offset+6u]);
                }
            }
        output->DoneRow();
        manager_.ClearModifiers();
        if (!manager_.SetSourceComponentOutput(false))
            throw std::runtime_error(
                "cannot restore direct-source component output");
        if (!manager_.SetSourceVisibilityOutput(false))
            throw std::runtime_error(
                "cannot restore direct-source visibility output");
        manager_.SetFlag(RTimmIrrad, false);
        direct_specular_only = 1;
        rand_samp = 1;
#ifdef _WIN32
        // Later transmission-lobe tracing must not depend on which rows the
        // parent happened to process.
        setrandstate(previous_state);
        samplendx = previous_index;
#endif
        if (!manager_.SetTargetOnlyOutput(true) ||
                !manager_.SetRayFilter(
                    &accept_solar_terminal, &filter_context_))
            throw std::runtime_error("cannot restore direct-lobe trace mode");
        return values;
    }

private:
    void build_source_map()
    {
        source_by_modifier_.clear();
        for (int source_index = 0; source_index < nsources; ++source_index) {
            if ((source[source_index].sflags & SVIRTUAL) ||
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
    int accumulation_;
    DirectLobeFilterContext filter_context_;
    int previous_direct_specular_only_;
    int (*previous_spawn_check_)(RAY *, const RAY *);
    std::map<std::string, int> source_by_modifier_;
    RcontribSimulManager manager_;
};

DirectLobeBackend::DirectLobeBackend(
    int worker_count, int accumulation,
    const std::vector<std::string> &render_options)
    : impl_(new Impl(worker_count, accumulation, render_options))
{
}

DirectLobeBackend::~DirectLobeBackend()
{
}

void DirectLobeBackend::load_scene(const std::string &octree, bool batch_sun)
{
    // marksources() constructs a tangent frame for each solar disk at load
    // time. All batch workers need the same frame, independent of wall time.
    const int saved_sampling = rand_samp;
    if (batch_sun)
        rand_samp = 0;
    impl_->load_scene(octree);
    if (batch_sun && saved_sampling) {
        rand_samp = saved_sampling;
        initurand(0);  // keep the requested Monte Carlo jitter within the frame
    }
}

void DirectLobeBackend::set_window_mirrors(
    const std::vector<std::string> &materials)
{
    impl_->set_window_mirrors(materials);
}

std::vector<float> DirectLobeBackend::trace(
    const std::vector<std::string> &modifiers,
    const std::vector<DirectLobeRay> &rays,
    DirectLobeTraceMode mode)
{
    return impl_->trace(modifiers, rays, mode);
}

void DirectLobeBackend::trace_shared_sun(const std::vector<std::string> &modifiers,
        const std::vector<DirectLobeSensor> &sensors, const SunOrigins &origins,
        int samples, int slot, int workers, float *flux, float *visible)
{
    impl_->trace_shared_sun(modifiers, sensors, origins, samples, slot, workers, flux, visible);
}

std::vector<float> DirectLobeBackend::trace_sun_irradiance(
    const std::vector<std::string> &modifiers,
    const std::vector<DirectLobeSensor> &sensors, int samples,
    std::vector<float> *total_irradiance,
    std::vector<float> *visible_fraction)
{
    return impl_->trace_sun_irradiance(
        modifiers, sensors, samples, total_irradiance, visible_fraction);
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
