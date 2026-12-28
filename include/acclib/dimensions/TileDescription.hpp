
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<
        class T_TileSize,
        class T_LeadingOffset = typename math::CT::make_IntFilled<T_TileSize::dim, 0>::type,
        class T_TrailingOffset = typename math::CT::make_IntFilled<T_TileSize::dim, 0>::type>
    struct TileDescription
    {
        enum
        {
            Dim = T_TileSize::dim
        };

        using TileCellSize = T_TileSize;
        using LeadingOffset = T_LeadingOffset;
        using TrailingOffset = T_TrailingOffset;
        using Type = TileDescription<TileCellSize, LeadingOffset, TrailingOffset>;

        using OriginTileSpan = typename math::CT::add<LeadingOffset, TileCellSize>::type;
        using FullTileSize = typename math::CT::add<OriginTileSpan, TrailingOffset>::type;
    };

}
