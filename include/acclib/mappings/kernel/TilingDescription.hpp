
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/dimensions/ExtentLayout.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/verify.hpp"

#include <stdexcept>

namespace acclib
{

    template<unsigned DIM, class TileCellSize_>
    class TilingDescription
    {
    public:
        enum
        {
            Dim = DIM
        };

        using TileCellSize = TileCellSize_;

        TilingDescription(
            NdVector<DIM> localCellExtent,
            NdVector<DIM> guardingTileCells = NdVector<DIM>::create(0))
            : gridTileCells(localCellExtent / TileCellSize::toRuntimeVector())
            ,
            guardingTileCells(guardingTileCells)
        {
            for(uint32_t d = 0; d < DIM; ++d)
            {
                int minTilesPerAxis = std::min(gridTileCells.x(), gridTileCells.y());
                if(DIM == AXES3)
                {
                    minTilesPerAxis = std::min(minTilesPerAxis, gridTileCells[2]);
                }
                ACCLIB_VERIFY(
                    (guardingTileCells[d] == 0 && gridTileCells[d] >= 1)
                    || gridTileCells[d] >= 2 * guardingTileCells[d] + 1);
            }
        }

        TilingDescription(TilingDescription const&) = default;

        HOST_DEVICE_INLINE NdVector<DIM> getGridTileCells() const
        {
            return this->gridTileCells;
        }

        HOST_DEVICE_INLINE NdVector<DIM> getGridTileCellsWithoutGuards() const
        {
            return this->gridTileCells - 2 * this->guardingTileCells;
        }

        HOST_DEVICE_INLINE NdVector<DIM> getGuardingTileCells() const
        {
            return guardingTileCells;
        }

        HOST_DEVICE_INLINE void setGridTileCells(NdVector<DIM> tileCellCount)
        {
            gridTileCells = tileCellCount;
        }

        HOST_INLINE NdVector<DIM> getRootTileCellCoordinate(NdVector<DIM> const globalOrigin) const
        {
            return globalOrigin / TileCellSize::toRuntimeVector();
        }

        HOST_DEVICE_INLINE NdVector<DIM> getTileCellSize() const
        {
            return TileCellSize::toRuntimeVector();
        }

        HOST_DEVICE_INLINE ExtentLayout<DIM> getCellLayout() const
        {
            return ExtentLayout<DIM>(
                TileCellSize::toRuntimeVector() * (gridTileCells - 2 * guardingTileCells),
                TileCellSize::toRuntimeVector() * guardingTileCells);
        }

        HOST_DEVICE_INLINE bool operator==(TilingDescription const& other)
        {
            return (gridTileCells == other.gridTileCells) && (guardingTileCells == other.guardingTileCells);
        }

        HOST_DEVICE_INLINE bool operator!=(TilingDescription const& other)
        {
            return !((*this) == other);
        }

    protected:
        ACCLIB_ALIGN(gridTileCells, NdVector<DIM>);
        ACCLIB_ALIGN(guardingTileCells, NdVector<DIM>);
    };

}
