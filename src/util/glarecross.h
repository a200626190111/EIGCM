#ifndef GLARECROSS_H
#define GLARECROSS_H

#include <stdint.h>

/* Native binary interchange between the estimators and dcglare2. */
#define GLARE_CROSS_MAGIC UINT32_C(0x45474331)
typedef struct {
    uint32_t magic, nviews, nsteps;
} GLARE_CROSS_HEADER;

typedef struct {
    uint32_t view, time;
    double direction[3];
    double weight;  /* 2 * source mean luminance * sample solid angle / P^2 */
} GLARE_CROSS_SAMPLE;

#ifdef __cplusplus
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

class GlareCrossWriter {
    std::FILE *file_ = nullptr;
    std::vector<GLARE_CROSS_SAMPLE> batch_;

    void flush()
    {
        if (!batch_.empty() && std::fwrite(batch_.data(), sizeof(batch_[0]),
                batch_.size(), file_) != batch_.size())
            throw std::runtime_error("cannot write cross-term samples");
        batch_.clear();
    }

public:
    GlareCrossWriter() = default;
    GlareCrossWriter(const GlareCrossWriter &) = delete;
    GlareCrossWriter &operator=(const GlareCrossWriter &) = delete;
    ~GlareCrossWriter() { if (file_) std::fclose(file_); }

    void open(const std::string &path, std::size_t nviews, std::size_t nsteps)
    {
        if (nviews > UINT32_MAX || nsteps > UINT32_MAX)
            throw std::runtime_error("cross-term output dimensions exceed format limits");
        file_ = std::fopen(path.c_str(), "wb");
        if (!file_)
            throw std::runtime_error("cannot open cross-term output '" + path + "'");
        // Radiance forks workers. Do not let children inherit unwritten stdio data.
        if (std::setvbuf(file_, nullptr, _IONBF, 0) != 0)
            throw std::runtime_error("cannot configure cross-term output");
        batch_.reserve(1024);
        const GLARE_CROSS_HEADER header = {GLARE_CROSS_MAGIC,
            static_cast<uint32_t>(nviews), static_cast<uint32_t>(nsteps)};
        if (std::fwrite(&header, sizeof(header), 1, file_) != 1)
            throw std::runtime_error("cannot write cross-term header");
    }

    template<class Direction>
    void add(std::size_t view, std::size_t time, const Direction &direction,
             double weight)
    {
        if (weight <= 0.0)
            return;
        const GLARE_CROSS_SAMPLE sample = {static_cast<uint32_t>(view),
            static_cast<uint32_t>(time),
            {direction[0], direction[1], direction[2]}, weight};
        batch_.push_back(sample);
        if (batch_.size() == 1024)
            flush();
    }

    void close()
    {
        if (!file_)
            return;
        flush();
        const int status = std::fclose(file_);
        file_ = nullptr;
        if (status != 0)
            throw std::runtime_error("cannot close cross-term output");
    }
};
#endif

#endif
