#ifndef DIRECT_SUN_WINDOWS_H
#define DIRECT_SUN_WINDOWS_H
#include "direct_lobe_backend.h"
#include <cstdint>

std::vector<float> trace_windows_sun(DirectLobeBackend &backend,
    const std::vector<std::string> &modifiers,
    const std::vector<DirectLobeSensor> &sensors, const SunOrigins &origins,
    int samples, int requested,
    bool quiet, int slot, uintptr_t shared, std::vector<float> *total,
    std::vector<float> &visible);
#endif
