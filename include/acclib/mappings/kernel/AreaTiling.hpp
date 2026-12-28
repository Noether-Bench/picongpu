

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/mappings/kernel/TilerConcept.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<uint32_t T_region, unsigned DIM>
    class AreaTilingMethods;


    template<unsigned DIM>
    class AreaTilingMethods<INNER + OUTER + GHOST_REGION, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const&, NdVector<DIM> const& blockGridDim)
        {
            return blockGridDim;
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
            Base const&,
            NdVector<DIM> const&,
            NdVector<DIM> const& _blockCoord)
        {
            return _blockCoord;
        }
    };


    template<unsigned DIM>
    class AreaTilingMethods<INNER, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base, NdVector<DIM> const& blockGridDim)
        {
            return blockGridDim - 4 * base.getGuardingTileCells();
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
            Base const& base,
            NdVector<DIM> const& blockGridDim,
            NdVector<DIM> const& _blockCoord)
        {
            return _blockCoord + 2 * base.getGuardingTileCells();
        }
    };


    template<unsigned DIM>
    class AreaTilingMethods<INNER + OUTER, DIM>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<DIM> launchGridExtent(Base const& base, NdVector<DIM> const& blockGridDim)
        {
            return blockGridDim - 2 * base.getGuardingTileCells();
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<DIM> getTileCellIndex(
            Base const& base,
            NdVector<DIM> const& blockGridDim,
            NdVector<DIM> const& _blockCoord)
        {
            return _blockCoord + base.getGuardingTileCells();
        }
    };



    template<>
    class AreaTilingMethods<GHOST_REGION, AXES2>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<AXES2> launchGridExtent(Base const& base, NdVector<AXES2> const& blockGridDim)
        {
            int const x = blockGridDim.x();
            int const y_ = blockGridDim.y() - 2 * base.getGuardingTileCells().y();

            int const xSlabBlocks = x * base.getGuardingTileCells().y();
            int const ySlabBlocks = y_ * base.getGuardingTileCells().x();

            return NdVector<AXES2>(xSlabBlocks + ySlabBlocks, 2);
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<AXES2> getTileCellIndex(
            Base const& base,
            NdVector<AXES2> const& blockGridDim,
            NdVector<AXES2> const& _blockCoord)
        {
            int const x = blockGridDim.x();

            int const xSlabBlocks = x * base.getGuardingTileCells().y();

            if(_blockCoord.x() < xSlabBlocks)
            {
                int const scratch_x = _blockCoord.x();
                return NdVector<AXES2>(
                    scratch_x % x,
                    scratch_x / x +
                        _blockCoord.y() * (blockGridDim.y() - base.getGuardingTileCells().y()));
            }
            else
            {
                int const scratch_x = _blockCoord.x() - xSlabBlocks;
                return NdVector<AXES2>(
                    scratch_x % base.getGuardingTileCells().x() +
                        _blockCoord.y() * (blockGridDim.x() - base.getGuardingTileCells().x()),
                    scratch_x / base.getGuardingTileCells().x() + base.getGuardingTileCells().y());
            }
        }
    };


    template<>
    class AreaTilingMethods<OUTER, AXES2>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<AXES2> launchGridExtent(Base const& base, NdVector<AXES2> const& blockGridDim)
        {
            NdVector<AXES2> const nonGuardExtent(blockGridDim - 2 * base.getGuardingTileCells());

            return AreaTilingMethods<GHOST_REGION, AXES2>{}.launchGridExtent(base, nonGuardExtent);
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<AXES2> getTileCellIndex(
            Base const& base,
            NdVector<AXES2> const& blockGridDim,
            NdVector<AXES2> const& _blockCoord)
        {
            NdVector<AXES2> const nonGuardExtent(blockGridDim - 2 * base.getGuardingTileCells());

            return AreaTilingMethods<GHOST_REGION, AXES2>{}.getTileCellIndex(base, nonGuardExtent, _blockCoord)
                   + base.getGuardingTileCells();
        }
    };

    template<>
    class AreaTilingMethods<GHOST_REGION, AXES3>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<AXES3> launchGridExtent(Base const& base, NdVector<AXES3> const& blockGridDim)
        {
            int const x = blockGridDim.x();
            int const x_ = blockGridDim.x() - 2 * base.getGuardingTileCells().x();
            int const y = blockGridDim.y();
            int const z_ = blockGridDim.z() - 2 * base.getGuardingTileCells().z();

            int const xyVolumeBlocks = x * y * base.getGuardingTileCells().z();
            int const zyVolumeBlocks = z_ * y * base.getGuardingTileCells().x();
            int const zxVolumeBlocks = z_ * x_ * base.getGuardingTileCells().y();

            return NdVector<AXES3>(xyVolumeBlocks + zxVolumeBlocks + zyVolumeBlocks, 2, 1);
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<AXES3> getTileCellIndex(
            Base const& base,
            NdVector<AXES3> const& blockGridDim,
            NdVector<AXES3> const& _blockCoord)
        {
            int const x = blockGridDim.x();
            int const x_ = blockGridDim.x() - 2 * base.getGuardingTileCells().x();
            int const y = blockGridDim.y();
            int const z_ = blockGridDim.z() - 2 * base.getGuardingTileCells().z();

            int const xyVolumeBlocks = x * y * base.getGuardingTileCells().z();
            int const zyVolumeBlocks = z_ * y * base.getGuardingTileCells().x();

            if(_blockCoord.x() < xyVolumeBlocks)
            {
                int const xyPlaneBlocks = x * y;
                int const scratch_x = _blockCoord.x();

                return NdVector<AXES3>(
                    scratch_x % x,
                    scratch_x / x % y,
                    scratch_x / xyPlaneBlocks +
                        _blockCoord.y() * (blockGridDim.z() - base.getGuardingTileCells().z()));
            }
            else if(_blockCoord.x() >= xyVolumeBlocks && _blockCoord.x() < xyVolumeBlocks + zyVolumeBlocks)
            {
                int const zyPlaneBlocks = z_ * y;
                int const scratch_x = _blockCoord.x() - xyVolumeBlocks;

                return NdVector<AXES3>(
                    scratch_x / zyPlaneBlocks +
                        _blockCoord.y() * (blockGridDim.x() - base.getGuardingTileCells().x()),
                    scratch_x % y,
                    scratch_x / y % z_ + base.getGuardingTileCells().z());
            }
            else
            {
                int const xzPlaneBlocks = x_ * z_;
                int const scratch_x = _blockCoord.x() - xyVolumeBlocks - zyVolumeBlocks;
                return NdVector<AXES3>(
                    (scratch_x % x_) + base.getGuardingTileCells().x(),
                    scratch_x / xzPlaneBlocks +
                        _blockCoord.y() * (blockGridDim.y() - base.getGuardingTileCells().y()),
                    scratch_x / x_ % z_ + base.getGuardingTileCells().z());
            }
        }
    };

    template<>
    class AreaTilingMethods<OUTER, AXES3>
    {
    public:
        template<class Base>
        HOST_INLINE static NdVector<AXES3> launchGridExtent(Base const& base, NdVector<AXES3> const& blockGridDim)
        {
            NdVector<AXES3> const nonGuardExtent(blockGridDim - 2 * base.getGuardingTileCells());

            return AreaTilingMethods<GHOST_REGION, AXES3>{}.launchGridExtent(base, nonGuardExtent);
        }

        template<class Base>
        HOST_DEVICE_INLINE static NdVector<AXES3> getTileCellIndex(
            Base const& base,
            NdVector<AXES3> const& blockGridDim,
            NdVector<AXES3> const& _blockCoord)
        {
            NdVector<AXES3> const nonGuardExtent(blockGridDim - 2 * base.getGuardingTileCells());

            return AreaTilingMethods<GHOST_REGION, AXES3>{}.getTileCellIndex(base, nonGuardExtent, _blockCoord)
                   + base.getGuardingTileCells();
        }
    };

}

namespace acclib
{
    template<uint32_t T_region, typename T_TilingDescription>
    class AreaTiling;

    template<uint32_t areaKind, template<unsigned, class> class descriptionTemplate, unsigned DIM, class TileCellSize_>
    class AreaTiling<areaKind, descriptionTemplate<DIM, TileCellSize_>> : public descriptionTemplate<DIM, TileCellSize_>
    {
    public:
        using BaseDescription = descriptionTemplate<DIM, TileCellSize_>;

        enum
        {
            RegionKind = areaKind,
            Dim = BaseDescription::Dim
        };

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE AreaTiling(BaseDescription base) : BaseDescription(base)
        {
        }

        AreaTiling(AreaTiling const&) = default;

        HOST_INLINE NdVector<DIM> launchGridExtent() const
        {
            return AreaTilingMethods<areaKind, DIM>::launchGridExtent(*this, this->getGridTileCells());
        }

        template<uint32_t T_indexOrigin = GHOST_REGION>
        HOST_DEVICE_INLINE NdVector<DIM> getTileCellIndex(NdVector<DIM> const& blockIdx) const
        {
            auto result
                = AreaTilingMethods<areaKind, DIM>::getTileCellIndex(*this, this->getGridTileCells(), blockIdx);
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

    template<uint32_t T_region>
    struct AreaTilerFactory
    {
        template<typename T_TilingDescription>
        HOST_INLINE auto operator()(T_TilingDescription tilingDescription) const
        {
            return AreaTiling<T_region, T_TilingDescription>{tilingDescription};
        }
    };

    template<uint32_t T_region, typename T_TilingDescription>
    HOST_INLINE auto makeAreaTiler(T_TilingDescription tilingDescription)
    {
        return AreaTilerFactory<T_region>{}(tilingDescription);
    }

}
