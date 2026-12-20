#ifndef SPECULAR_WINDOWS_H
#define SPECULAR_WINDOWS_H

#include "specular_rcontrib_backend.h"
#include <functional>

class SpecularWindowsPool {
public:
    using Rays = std::vector<SpecularContribRay>;
    using Names = std::vector<std::string>;
    using LocalTrace = std::function<std::vector<float>(const Rays &)>;
    SpecularWindowsPool(int limit, const Names &options, bool specular, bool filter);
    ~SpecularWindowsPool();
    size_t size() const;
    void load(const std::string &scene);
    std::vector<float> trace(const Names &modifiers, const Names &reflections,
        const Rays &rays, const LocalTrace &local);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

int run_specular_worker(const char *request, const char *reply);

#endif
