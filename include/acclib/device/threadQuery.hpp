
#pragma once

#include "acclib/dimensions/NdVector.hpp"

#include <alpaka/alpaka.hpp>

#include <cstdint>

namespace acclib::device
{
    template<typename T_Backend>
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE static auto blockExtentOf(T_Backend const& acc)
    {
        auto blockWorkExtent = ::alpaka::getWorkDiv<::alpaka::Block, ::alpaka::Threads>(acc);
        constexpr uint32_t dim = ::alpaka::Dim<decltype(blockWorkExtent)>::value;
        return NdVector<dim>(blockWorkExtent);
    }

    template<typename T_Backend>
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE static auto gridExtentOf(T_Backend const& acc)
    {
        auto gridWorkExtent = ::alpaka::getWorkDiv<::alpaka::Grid, ::alpaka::Blocks>(acc);
        constexpr uint32_t dim = ::alpaka::Dim<decltype(gridWorkExtent)>::value;
        return NdVector<dim>(gridWorkExtent);
    }

    template<typename T_Backend>
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE static auto threadIndexOf(T_Backend const& acc)
    {
        auto threadBlockIndex = ::alpaka::getIdx<::alpaka::Block, ::alpaka::Threads>(acc);
        constexpr uint32_t dim = ::alpaka::Dim<decltype(threadBlockIndex)>::value;
        return NdVector<dim>(threadBlockIndex);
    }

    template<typename T_Backend>
    ALPAKA_FN_HOST_ACC ALPAKA_FN_INLINE static auto blockIndexOf(T_Backend const& acc)
    {
        auto blockGridIndex = ::alpaka::getIdx<::alpaka::Grid, ::alpaka::Blocks>(acc);
        constexpr uint32_t dim = ::alpaka::Dim<decltype(blockGridIndex)>::value;
        return NdVector<dim>(blockGridIndex);
    }
}
