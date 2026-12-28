

#pragma once

#include <acclib/backendHelper/acc.hpp>

#include <cstdint>

#include <mallocMC/mallocMC.hpp>

namespace plasmasim
{
    constexpr uint32_t blockSize = 128U * 1024U * 1024U;
    constexpr uint32_t pageSize = 128U * 1024U;
    constexpr uint32_t wastefactor = 2U;
    using DeviceHeapSettings
        = mallocMC::CreationPolicies::FlatterScatterAlloc::DefaultHeapConfig<blockSize, pageSize, wastefactor>;

    using DeviceMemoryPool = mallocMC::Allocator<
        alpaka::AccToTag<acclib::Acc<AXES1>>,
        mallocMC::CreationPolicies::FlatterScatter<DeviceHeapSettings>,
        mallocMC::DistributionPolicies::Noop,
        mallocMC::OOMPolicies::ReturnNull,
        mallocMC::ReservePoolPolicies::AlpakaBuf<acclib::Acc<AXES1>>,
        mallocMC::AlignmentPolicies::Shrink<>>;

}
