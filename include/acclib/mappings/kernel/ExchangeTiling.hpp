

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/TilerConcept.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace detail
    {
        template<uint32_t areaKind, unsigned DIM>
        class ExchangeTilingMethods
        {
        public:
            template<class Base>
            HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base, uint32_t exchangeMode)
            {
                return base.getGridTileCells();
            }

            template<class Base>
            HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
                Base const& base,
                NdVector<DIM> const& _blockCoord,
                uint32_t exchangeMode)
            {
                return _blockCoord;
            }
        };


        template<unsigned DIM>
        class ExchangeTilingMethods<GHOST_REGION, DIM>
        {
        public:
            template<class Base>
            HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base, uint32_t exchangeMode)
            {
                NdVector<DIM> const guardTileCells = base.getGuardingTileCells();
                NdVector<DIM> result(base.getGridTileCells() - 2 * guardTileCells);

                NdVector<DIM> const directions = Mask::getNeighbourOffsets<DIM>(exchangeMode);

                for(uint32_t d = 0; d < DIM; ++d)
                {
                    if(directions[d] != 0)
                        result[d] = guardTileCells[d];
                }

                return result;
            }

            template<class Base>
            HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
                Base const& base,
                NdVector<DIM> const& _blockCoord,
                uint32_t exchangeMode)
            {
                NdVector<DIM> result(_blockCoord);

                NdVector<DIM> const directions = Mask::getNeighbourOffsets<DIM>(exchangeMode);
                NdVector<DIM> const guardTileCells = base.getGuardingTileCells();

                for(uint32_t d = 0; d < DIM; ++d)
                {
                    if(directions[d] == 0)
                        result[d] += guardTileCells[d];
                    else if(directions[d] == 1)
                        result[d] += base.getGridTileCells()[d] - guardTileCells[d];
                }

                return result;
            }
        };


        template<unsigned DIM>
        class ExchangeTilingMethods<OUTER, DIM>
        {
        public:
            template<class Base>
            HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base, uint32_t exchangeMode)
            {
                NdVector<DIM> result(base.getGridTileCells() - 4 * base.getGuardingTileCells());

                NdVector<DIM> directions = Mask::getNeighbourOffsets<DIM>(exchangeMode);

                for(uint32_t d = 0; d < DIM; ++d)
                {
                    if(directions[d] != 0)
                        result[d] = base.getGuardingTileCells()[d];
                }

                return result;
            }

            template<class Base>
            HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
                Base const& base,
                NdVector<DIM> const& _blockCoord,
                uint32_t exchangeMode)
            {
                NdVector<DIM> result(_blockCoord);

                NdVector<DIM> directions = Mask::getNeighbourOffsets<DIM>(exchangeMode);

                NdVector<DIM> guardBlockWidth = base.getGuardingTileCells();

                for(uint32_t d = 0; d < DIM; ++d)
                {
                    switch(directions[d])
                    {
                    case 0:
                        result[d] += 2 * guardBlockWidth[d];
                        break;
                    case -1:
                        result[d] += guardBlockWidth[d];
                        break;
                    case 1:
                        result[d] += base.getGridTileCells()[d] - 2 * guardBlockWidth[d];
                        break;
                    }
                }

                return result;
            }
        };
    }

    template<uint32_t areaKind, class descriptionTemplate>
    class ExchangeTiling;

    template<uint32_t areaKind, template<unsigned, class> class descriptionTemplate, unsigned DIM, class TileCellSize_>
    class ExchangeTiling<areaKind, descriptionTemplate<DIM, TileCellSize_>> : public descriptionTemplate<DIM, TileCellSize_>
    {
    private:
        uint32_t exchangeMode;

    public:
        using BaseDescription = descriptionTemplate<DIM, TileCellSize_>;

        enum
        {
            Dim = BaseDescription::Dim
        };

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE ExchangeTiling(BaseDescription base, uint32_t exchangeMode) : BaseDescription(base), exchangeMode(exchangeMode)
        {
        }

        ExchangeTiling(ExchangeTiling const&) = default;

        HOST_DEVICE_INLINE uint32_t getExchangeDirection() const
        {
            return exchangeMode;
        }

        HOST_INLINE NdVector<DIM> launchGridExtent() const
        {
            return detail::ExchangeTilingMethods<areaKind, DIM>::launchGridExtent(*this, exchangeMode);
        }

        template<uint32_t T_indexOrigin = GHOST_REGION>
        HOST_DEVICE_INLINE NdVector<DIM> getTileCellIndex(NdVector<DIM> const& blockIdx) const
        {
            auto result = detail::ExchangeTilingMethods<areaKind, DIM>::getTileCellIndex(*this, blockIdx, exchangeMode);
            if constexpr(T_indexOrigin == INNER)
            {
                result = result - 2 * this->getGuardingTileCells();
            }
            if constexpr(T_indexOrigin == OUTER)
            {
                result = result - this->getGuardingTileCells();
            }
            return result;
        }
    };

}
