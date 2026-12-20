// Windows has no fork-based Radiance manager. Use the original executable
// for disjoint sensor rows or position/time cells. Only the parent
// computes glare terms and writes the user's files.
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include "direct_sun_windows.h"
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct Handle {
    HANDLE value = nullptr;
    Handle() = default;
    Handle(const Handle &) = delete;
    Handle &operator=(const Handle &) = delete;
    ~Handle() { if (value) CloseHandle(value); }
};

struct Children {
    std::vector<HANDLE> running;
    ~Children() {
        for (HANDLE child : running) {
            if (WaitForSingleObject(child, 0) == WAIT_TIMEOUT)
                TerminateProcess(child, 1);
            WaitForSingleObject(child, INFINITE);
            CloseHandle(child);
        }
    }
    void wait() {
        for (HANDLE child : running) {
            DWORD status;
            if (WaitForSingleObject(child, INFINITE) != WAIT_OBJECT_0 ||
                !GetExitCodeProcess(child, &status) || status != 0)
                throw std::runtime_error("direct-sun worker failed");
        }
    }
};

struct Mapping {
    float *data;
    Mapping(HANDLE handle, size_t bytes)
        : data(static_cast<float *>(MapViewOfFile(handle, FILE_MAP_WRITE, 0, 0, bytes))) {
        if (!data) throw std::runtime_error("cannot map direct-sun results");
    }
    ~Mapping() { UnmapViewOfFile(data); }
};

int count_workers(size_t rows, size_t times, int samples, int requested) {
    // Avoid paying for a process and scene reload on short weather slices.
    const double work = double(rows) * times * samples;
    const DWORD cpus = GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
    return int(std::min({double(requested), double(rows), double(cpus ? cpus : 1),
        std::max(1., work / 250000.)}));
}

void start_children(Children &kids, HANDLE mapping, int count) {
    std::vector<wchar_t> exe(32768);
    DWORD len = GetModuleFileNameW(nullptr, exe.data(), DWORD(exe.size()));
    if (!len || len >= exe.size())
        throw std::runtime_error("cannot locate directlobecontrast");
    // Do not pass output files, pipes or unrelated handles to the children.
    SIZE_T bytes = 0;
    InitializeProcThreadAttributeList(nullptr, 1, 0, &bytes);
    std::vector<unsigned char> buf(bytes);
    STARTUPINFOEXW si = {};
    si.StartupInfo.cb = sizeof(si);
    si.lpAttributeList = reinterpret_cast<LPPROC_THREAD_ATTRIBUTE_LIST>(buf.data());
    if (!InitializeProcThreadAttributeList(si.lpAttributeList, 1, 0, &bytes))
        throw std::runtime_error("cannot initialize worker handle list");
    struct Cleanup {
        LPPROC_THREAD_ATTRIBUTE_LIST list;
        ~Cleanup() { DeleteProcThreadAttributeList(list); }
    } cleanup{si.lpAttributeList};
    if (!UpdateProcThreadAttribute(si.lpAttributeList, 0,
            PROC_THREAD_ATTRIBUTE_HANDLE_LIST, &mapping, sizeof(mapping), nullptr, nullptr))
        throw std::runtime_error("cannot restrict worker handle list");
    kids.running.reserve(count - 1);
    for (int i = 1; i < count; ++i) {
        std::wstring cmd = std::wstring(GetCommandLineW()) + L" --_sun-worker " +
            std::to_wstring(i) + L" " + std::to_wstring(reinterpret_cast<uintptr_t>(mapping));
        PROCESS_INFORMATION proc = {};
        if (!CreateProcessW(exe.data(), &cmd[0], nullptr, nullptr, TRUE,
                DETACHED_PROCESS | EXTENDED_STARTUPINFO_PRESENT, nullptr, nullptr,
                &si.StartupInfo, &proc))
            throw std::runtime_error("cannot start direct-sun worker, error " +
                std::to_string(GetLastError()));
        CloseHandle(proc.hThread);
        kids.running.push_back(proc.hProcess);
    }
}
}

std::vector<float> trace_windows_sun(DirectLobeBackend &backend,
    const std::vector<std::string> &modifiers,
    const std::vector<DirectLobeSensor> &sensors, const SunOrigins &origins,
    int samples, int requested,
    bool quiet, int slot, uintptr_t shared, std::vector<float> *total,
    std::vector<float> &visible)
{
    const size_t rows = sensors.size(), times = modifiers.size();
    const size_t channels = total ? 7 : 4;
    if (!times || rows > SIZE_MAX / sizeof(float) / channels / times)
        throw std::runtime_error("direct-sun output too large");
    const bool share = !origins.empty();
    const int count = share ? count_workers(origins.size()*times, 1, samples, requested)
                            : count_workers(rows, times, samples, requested);
    if (slot < 0 || slot >= count || (slot != 0) != (shared != 0))
        throw std::runtime_error("invalid direct-sun worker assignment");
    if (!quiet && !slot)
        std::fprintf(stderr, "directlobecontrast: Windows batch workers: %d\n", count);
    if (count == 1 && share) {
        std::vector<float> flux(3*rows*times);
        visible.resize(rows*times);
        backend.trace_shared_sun(modifiers, sensors, origins, samples, 0, 1,
                                 flux.data(), visible.data());
        return flux;
    }
    if (count == 1)
        return backend.trace_sun_irradiance(modifiers, sensors, samples, total, &visible);

    // Each process writes only its assigned cells.
    const size_t cells = times * rows;
    const uint64_t bytes = cells * channels * sizeof(float);
    Handle handle;
    if (slot) {
        handle.value = reinterpret_cast<HANDLE>(shared);
    } else {
        SECURITY_ATTRIBUTES sa = {sizeof(sa), nullptr, TRUE};
        handle.value = CreateFileMappingW(INVALID_HANDLE_VALUE, &sa,
            PAGE_READWRITE, DWORD(bytes >> 32), DWORD(bytes), nullptr);
        if (!handle.value)
            throw std::runtime_error("cannot allocate direct-sun shared results");
    }
    Mapping out(handle.value, size_t(bytes));
    Children kids;
    if (!slot)
        start_children(kids, handle.value, count);
    if (share) {
        backend.trace_shared_sun(modifiers, sensors, origins, samples, slot, count,
                                 out.data, out.data + 3*cells);
        if (slot) return {};
        kids.wait();
        visible.assign(out.data + 3*cells, out.data + 4*cells);
        return std::vector<float>(out.data, out.data + 3*cells);
    }
    const size_t begin = rows * slot / count, end = rows * (slot + 1) / count;
    const std::vector<DirectLobeSensor> part(sensors.begin()+begin, sensors.begin()+end);
    std::vector<float> local_total, local_visible;
    const std::vector<float> flux = backend.trace_sun_irradiance(
        modifiers, part, samples, total ? &local_total : nullptr, &local_visible);
    const size_t n = (end - begin) * times;
    if (flux.size() != 3*n || local_visible.size() != n ||
            (total && local_total.size() != 3*n))
        throw std::runtime_error("invalid direct-sun worker output size");
    std::copy(flux.begin(), flux.end(), out.data + 3*begin*times);
    std::copy(local_visible.begin(), local_visible.end(), out.data + 3*cells + begin*times);
    if (total)
        std::copy(local_total.begin(), local_total.end(), out.data + 4*cells + 3*begin*times);
    if (slot)
        return {};
    kids.wait();
    visible.assign(out.data + 3*cells, out.data + 4*cells);
    if (total)
        total->assign(out.data + 4*cells, out.data + 7*cells);
    return std::vector<float>(out.data, out.data + 3*cells);
}
