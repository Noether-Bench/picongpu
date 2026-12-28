

#pragma once

#include <acclib/mappings/kernel/TilingDescription.hpp>
#include <acclib/math/Vector.hpp>

#include <array>

namespace plasmasim
{
    constexpr size_t reservedDeviceMemorySize = 400 * 1024 * 1024;

    namespace mCT = acclib::math::CT;
    using TileCellSize = typename mCT::truncateTo<mCT::Int<8, 8, 4>, spatialDims>::type;

    static constexpr uint32_t numPageSlots = acclib::math::CT::extentProd<TileCellSize>::type::value;

    using TilingDesc = TilingDescription<spatialDims, TileCellSize>;

    using GuardCellCount = typename mCT::truncateTo<mCT::Int<1, 1, 1>, spatialDims>::type;

    struct StandardExchangeMemCfg
    {
        static constexpr uint32_t EXCHANGE_X_BUFFER_BYTES = 4 * 1024 * 1024;
        static constexpr uint32_t EXCHANGE_Y_BUFFER_BYTES = 6 * 1024 * 1024;
        static constexpr uint32_t EXCHANGE_Z_BUFFER_BYTES = 64 * 1024 * 1024;
        static constexpr uint32_t EDGE_BUFFER_BYTES = 2 * 1024 * 1024;
        static constexpr uint32_t CORNER_BUFFER_BYTES = 512 * 1024;

        using REF_LOCAL_DOMAIN_SIZE = mCT::Int<0, 0, 0>;
        std::array<scalar_X, 3> const AXIS_SCALE_FACTORS = {{0.0, 0.0, 0.0}};
    };

    constexpr uint32_t fieldScratchNumSlots = 1;

    constexpr bool fieldScratchSupportGatherCommunication = true;

}
