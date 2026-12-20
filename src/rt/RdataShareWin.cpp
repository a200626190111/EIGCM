// In-process storage for the EIGCM renderers. Only anonymous output
// channels are used on Windows, so no file mapping or fork is needed.
#include "RcontribSimulManager.h"
#include <cstdlib>
#include <stdexcept>

const char RDSnoname[] = "<unnamed_channel>";
RdataShare::~RdataShare() { freeqstr(chName); }

RdataShareMap::RdataShareMap(const char *name, int flags, size_t size)
    : mmorg(NULL), bufCount(0)
{
    if (name || !size || (flags & (RDSread | RDSwrite)) != (RDSread | RDSwrite))
        throw std::invalid_argument("Windows renderer requires an anonymous read/write channel");
    mmorg = std::calloc(1, size);
    if (!mmorg) throw std::bad_alloc();
    mode = flags;
    osiz = size;
}

RdataShareMap::~RdataShareMap() { std::free(mmorg); }

size_t RdataShareMap::Resize(size_t size)
{
    if (size > osiz || bufCount) return 0;
    if (size) osiz = size;
    return osiz;
}

void *RdataShareMap::GetMemory(size_t offset, size_t length, int)
{
    if (offset > osiz || length > osiz - offset)
        throw std::out_of_range("Renderer output exceeds channel size");
    ++bufCount;
    return static_cast<char *>(mmorg) + offset;
}

bool RdataShareMap::ReleaseMemory(void *ptr, int)
{
    if (!bufCount || ptr < mmorg || ptr >= static_cast<char *>(mmorg) + osiz)
        return false;
    --bufCount;
    return true;
}

RdataShare *mapDataShare(const char *name, RCOutputOp, size_t size)
{
    return new RdataShareMap(name, RDSread | RDSwrite | RDSextend, size);
}
