

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/TilerConcept.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<uint32_t areaKind, unsigned DIM>
    class StepTilingMethods;


    template<unsigned DIM>
    class StepTilingMethods<INNER + OUTER + GHOST_REGION, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base)
        {
            return base.getGridTileCells();
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> shift(Base const& base, NdVector<DIM> const& value)
        {
            return value;
        }
    };


    template<unsigned DIM>
    class StepTilingMethods<INNER, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base)
        {
            return base.getGridTileCells() - 4 * base.getGuardingTileCells();
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> shift(Base const& base, NdVector<DIM> const& value)
        {
            return value + 2 * base.getGuardingTileCells();
        }
    };


    template<unsigned DIM>
    class StepTilingMethods<INNER + OUTER, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base)
        {
            return base.getGridTileCells() - 2 * base.getGuardingTileCells();
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> shift(Base const& base, NdVector<DIM> const& value)
        {
            return value + base.getGuardingTileCells();
        }
    };

}

namespace acclib
{
    template<uint32_t areaKind, uint32_t T_step, class descriptionTemplate>
    class StepTiling;

    template<
        uint32_t areaKind,
        uint32_t T_step,
        template<unsigned, class> class descriptionTemplate,
        unsigned DIM,
        class TileCellSize_>
    class StepTiling<areaKind, T_step, descriptionTemplate<DIM, TileCellSize_>> : public descriptionTemplate<DIM, TileCellSize_>
    {
    public:
        using BaseDescription = descriptionTemplate<DIM, TileCellSize_>;

        static constexpr uint32_t stride = T_step;

        enum
        {
            RegionKind = areaKind,
            Dim = BaseDescription::Dim,
        };

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE StepTiling(BaseDescription base) : BaseDescription(base), offset()
        {
        }

        StepTiling(StepTiling const&) = default;

        HOST_INLINE NdVector<DIM> launchGridExtent() const
        {
            return (StepTilingMethods<areaKind, DIM>::launchGridExtent(*this) - offset + stride - 1) / stride;
        }

        template<uint32_t T_indexOrigin = GHOST_REGION>
        HOST_DEVICE_INLINE NdVector<DIM> getTileCellIndex(NdVector<DIM> const& blockIdx) const
        {
            NdVector<DIM> const sampledBlockCoord((blockIdx * stride) + offset);
            auto result = StepTilingMethods<areaKind, DIM>::shift(*this, sampledBlockCoord);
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

        HOST_DEVICE_INLINE NdVector<DIM> getOffset() const
        {
            return offset;
        }

        HOST_DEVICE_INLINE void assignOffset(NdVector<DIM> const offset)
        {
            this->offset = offset;
        }

        bool next()
        {
            int flatOffset = acclib::math::linearize(NdVector<DIM>::create(stride), offset);
            flatOffset++;
            offset = acclib::math::linearToNdCoords(NdVector<DIM>::create(stride), flatOffset);
            if(flatOffset >= NdVector<DIM>::create(stride).componentProduct())
                return false;
            if(launchGridExtent().componentProduct() == 0)
                return next();
            return true;
        }

    private:
        ACCLIB_ALIGN(offset, NdVector<DIM>);
    };

    template<uint32_t T_region, uint32_t T_step>
    struct StepAreaTilerFactory
    {
        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return StepTiling<T_region, T_step, T_TilingDescription>{tilingDescription};
        }
    };

    template<uint32_t T_region, uint32_t T_step, typename T_TilingDescription>
    HOST_INLINE auto makeStepAreaTiler(T_TilingDescription tilingDescription)
    {
        return StepAreaTilerFactory<T_region, T_step>{}(tilingDescription);
    }

}
