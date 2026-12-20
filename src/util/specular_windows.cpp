// The embedded renderer has process-global state. Keep a scene per worker,
// using one request/response per assigned set of 64-ray blocks, not per ray.
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include "specular_windows.h"
#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <type_traits>

namespace {
using Names = SpecularWindowsPool::Names;
using Rays = SpecularWindowsPool::Rays;
const size_t block = 64;
static_assert(std::is_trivially_copyable<SpecularContribRay>::value, "invalid ray layout");

struct Handle {
    HANDLE h = nullptr;
    Handle() = default;
    Handle(const Handle &) = delete;
    Handle &operator=(const Handle &) = delete;
    void reset() { if (h) CloseHandle(h); h = nullptr; }
    ~Handle() { reset(); }
};

void send_bytes(HANDLE pipe, const void *src, size_t bytes)
{
    const char *ptr = static_cast<const char *>(src);
    while (bytes) {
        DWORD sent;
        if (!WriteFile(pipe, ptr, DWORD(std::min<size_t>(bytes, 1u<<20)), &sent, nullptr) || !sent)
            throw std::runtime_error("cannot send specular worker data");
        ptr += sent;
        bytes -= sent;
    }
}

void receive(HANDLE pipe, void *dest, size_t bytes)
{
    char *ptr = static_cast<char *>(dest);
    while (bytes) {
        DWORD got;
        if (!ReadFile(pipe, ptr, DWORD(std::min<size_t>(bytes, 1u<<20)), &got, nullptr) || !got)
            throw std::runtime_error("specular worker pipe closed before reply");
        ptr += got;
        bytes -= got;
    }
}

// A length-prefixed string table avoids thousands of pipe writes per batch.
void send_names(HANDLE pipe, const Names &names)
{
    std::string buf;
    for (const auto &s : names) {
        buf += s;
        buf += '\0';
    }
    if (buf.size() > 1u<<26) throw std::runtime_error("specular name table too large");
    const uint32_t len = uint32_t(buf.size());
    send_bytes(pipe, &len, sizeof(len));
    send_bytes(pipe, buf.data(), len);
}

Names receive_names(HANDLE pipe)
{
    uint32_t len;
    receive(pipe, &len, sizeof(len));
    if (len > 1u<<26) throw std::runtime_error("bad worker table size");
    std::string buf(len, '\0');
    if (len) receive(pipe, &buf[0], len);
    Names names;
    for (size_t pos=0; pos<len;) {
        const size_t end = buf.find('\0', pos);
        if (end == std::string::npos) throw std::runtime_error("truncated worker table");
        names.emplace_back(buf, pos, end-pos);
        pos = end+1;
    }
    return names;
}

struct Worker {
    Handle input, output, process;

    Worker(const std::string &scene, const Names &options, uint32_t flags)
    {
        SECURITY_ATTRIBUTES sa = {sizeof(sa), nullptr, TRUE};
        Handle read_end, write_end;
        if (!CreatePipe(&read_end.h, &input.h, &sa, 1u<<18) ||
            !CreatePipe(&output.h, &write_end.h, &sa, 1u<<18))
            throw std::runtime_error("cannot create specular worker pipes");
        // Inherit only this pair, never other workers' ends or matrix files.
        HANDLE inherited[] = {read_end.h, write_end.h};
        SIZE_T bytes = 0;
        InitializeProcThreadAttributeList(nullptr, 1, 0, &bytes);
        std::vector<unsigned char> storage(bytes);
        STARTUPINFOEXW si = {};
        si.StartupInfo.cb = sizeof(si);
        si.lpAttributeList = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(storage.data());
        if (!InitializeProcThreadAttributeList(si.lpAttributeList, 1, 0, &bytes))
            throw std::runtime_error("cannot initialize specular worker handle list");
        struct Cleanup {
            LPPROC_THREAD_ATTRIBUTE_LIST list;
            ~Cleanup() { DeleteProcThreadAttributeList(list); }
        } cleanup{si.lpAttributeList};
        if (!UpdateProcThreadAttribute(si.lpAttributeList, 0,
            PROC_THREAD_ATTRIBUTE_HANDLE_LIST, inherited, sizeof(inherited), nullptr, nullptr))
            throw std::runtime_error("cannot restrict specular worker handles");
        std::vector<wchar_t> path(32768);
        const DWORD len = GetModuleFileNameW(nullptr, path.data(), DWORD(path.size()));
        if (!len || len >= path.size()) throw std::runtime_error("cannot locate specularcontrast");
        std::wstring cmd = L"specularcontrast --_specular-worker " +
            std::to_wstring(reinterpret_cast<uintptr_t>(read_end.h)) + L" " +
            std::to_wstring(reinterpret_cast<uintptr_t>(write_end.h));
        PROCESS_INFORMATION pi = {};
        if (!CreateProcessW(path.data(), &cmd[0], nullptr, nullptr, TRUE,
                EXTENDED_STARTUPINFO_PRESENT | DETACHED_PROCESS, nullptr, nullptr,
                &si.StartupInfo, &pi))
            throw std::runtime_error("cannot start specular worker, error " +
                                     std::to_string(GetLastError()));
        process.h = pi.hProcess;
        CloseHandle(pi.hThread);
        read_end.reset();
        write_end.reset();
        send_bytes(input.h, &flags, sizeof(flags));
        send_names(input.h, Names{scene});
        send_names(input.h, options);
    }

    ~Worker()
    {
        // EOF also releases a worker if the parent exits during a batch.
        input.reset();
        output.reset();
        if (WaitForSingleObject(process.h, 5000) == WAIT_TIMEOUT) {
            TerminateProcess(process.h, 1);
            WaitForSingleObject(process.h, INFINITE);
        }
    }

    void submit(const Names &modifiers, const Names &reflections, const Rays &part)
    {
        const uint64_t size = part.size();
        send_bytes(input.h, &size, sizeof(size));
        send_names(input.h, modifiers);
        send_names(input.h, reflections);
        send_bytes(input.h, part.data(), size * sizeof(part[0]));
    }
};

HANDLE parse_pipe(const char *value)
{
    char *end;
    errno = 0;
    const uintptr_t id = std::strtoull(value, &end, 10);
    HANDLE pipe = reinterpret_cast<HANDLE>(id);
    if (errno || !id || *end || GetFileType(pipe) != FILE_TYPE_PIPE)
        throw std::runtime_error("invalid specular worker pipe");
    return pipe;
}
} // namespace

int run_specular_worker(const char *request, const char *reply)
{
    HANDLE in = parse_pipe(request), out = parse_pipe(reply);
    uint32_t flags;
    receive(in, &flags, sizeof(flags));
    const Names scene = receive_names(in), options = receive_names(in);
    if (scene.size()!=1 || flags>3) throw std::runtime_error("invalid specular worker setup");
    SpecularRcontribBackend backend(1, options, flags & 1, flags & 2);
    backend.load_scene(scene[0]);
    Rays part;
    for (;;) {
        uint64_t count;
        DWORD got = 0;
        if (!ReadFile(in, &count, sizeof(count), &got, nullptr)) {
            if (GetLastError()==ERROR_BROKEN_PIPE) return 0;
            throw std::runtime_error("cannot read specular worker request");
        }
        if (got!=sizeof(count) || !count || count>INT_MAX)
            throw std::runtime_error("invalid specular worker ray count");
        const Names modifiers = receive_names(in), reflections = receive_names(in);
        if (flags & 2) backend.set_reflection_modifiers(reflections);
        part.resize(size_t(count));
        receive(in, part.data(), part.size()*sizeof(part[0]));
        const std::vector<float> rgb = backend.trace(modifiers, part);
        if (rgb.size()!=3*part.size()) throw std::runtime_error("incomplete worker rows");
        send_bytes(out, rgb.data(), rgb.size()*sizeof(float));
    }
}

struct SpecularWindowsPool::Impl {
    size_t limit;
    Names options;
    uint32_t flags;
    std::string scene;
    std::vector<std::unique_ptr<Worker>> children;
};

SpecularWindowsPool::SpecularWindowsPool(int limit, const Names &options,
        bool specular, bool filter) : impl_(new Impl)
{
    const DWORD cpus = GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
    impl_->limit = std::min<size_t>(limit, cpus ? cpus : 1);
    impl_->options = options;
    impl_->flags = (specular ? 1u : 0u) | (filter ? 2u : 0u);
}

SpecularWindowsPool::~SpecularWindowsPool() = default;

size_t SpecularWindowsPool::size() const
{
    return impl_->children.size()+1;
}

void SpecularWindowsPool::load(const std::string &scene)
{
    impl_->children.clear();
    impl_->scene = scene;
}

std::vector<float> SpecularWindowsPool::trace(const Names &modifiers,
    const Names &reflections, const Rays &rays, const LocalTrace &local)
{
    // Do not launch workers for tiny pilot runs. Once a pool is available,
    // smaller follow-up batches can use it without another scene load.
    auto &workers = impl_->children;
    const size_t count = std::min(impl_->limit, std::max((rays.size()+4095)/8192,
        std::min(workers.size()+1, rays.size()/1024)));
    if (count < 2) return local(rays);
    workers.reserve(count-1);
    while (workers.size()+1 < count)
        workers.emplace_back(new Worker(impl_->scene, impl_->options, impl_->flags));

    // Interleave blocks so expensive reflection paths do not all land on
    // one worker. Send all its blocks together, then restore original order.
    Rays part;
    std::vector<size_t> assigned(count);
    part.reserve(((rays.size()+count*block-1)/(count*block))*block);
    for (size_t slot=0; slot<count; ++slot) {
        part.clear();
        for (size_t i=slot*block; i<rays.size(); i+=count*block)
            part.insert(part.end(), rays.begin()+i, rays.begin()+std::min(rays.size(), i+block));
        assigned[slot] = part.size();
        if (slot+1<count)
            workers[slot]->submit(modifiers, reflections, part);
    }
    std::vector<float> rgb = local(part), result(3*rays.size());
    for (size_t slot=count; slot-- > 0;) {
        if (slot+1<count) {
            rgb.resize(3*assigned[slot]);
            receive(workers[slot]->output.h, rgb.data(), rgb.size()*sizeof(float));
        }
        size_t offset = 0;
        for (size_t i=slot*block; i<rays.size(); i+=count*block) {
            const size_t len = 3*std::min(block, rays.size()-i);
            std::copy_n(rgb.data()+offset, len, result.data()+3*i);
            offset += len;
        }
    }
    return result;
}
