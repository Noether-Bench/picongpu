

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<
        uint32_t T_areaKind,
        template<unsigned, typename> class T_TilingDescription,
        unsigned T_spaceDim,
        typename T_TileCellSize>
    class TilerConcept : public T_TilingDescription<T_spaceDim, T_TileCellSize>
    {
    public:
        using BaseDescription = T_TilingDescription<T_spaceDim, T_TileCellSize>;

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE TilerConcept(T_TilingDescription<T_spaceDim, T_TileCellSize> base);

        HOST_INLINE NdVector<T_spaceDim> launchGridExtent() const;

        HOST_DEVICE_INLINE NdVector<T_spaceDim> getTileCellIndex(NdVector<T_spaceDim> const& blockIdx) const;
    };

    class TilerFactoryConcept
    {
    public:
        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const;
    };

}
