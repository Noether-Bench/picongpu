

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_BaseTiler>
    class RangeTiling : T_BaseTiler
    {
    public:
        using BaseDescription = T_BaseTiler;
        using BaseDescription::getGuardingTileCells;
        using BaseDescription::getTileCellSize;

        static constexpr uint32_t Dim = BaseDescription::Dim;

        using TileCellSize = typename BaseDescription::TileCellSize;

        HOST_INLINE RangeTiling(BaseDescription const& base, uint32_t const begin, uint32_t const end)
            : BaseDescription(base)
            , baseGridExtent(base.launchGridExtent())
            , callerStartIndex(begin)
            , requestedEnd(end)
        {
            clampWindow();
        }

        RangeTiling(RangeTiling const&) = default;

        HOST_INLINE NdVector<AXES1> launchGridExtent()
        {
            clampWindow();
            return {size()};
        }

        HOST_DEVICE_INLINE uint32_t size() const
        {
            return stopIdx - firstIdx;
        }

        HOST_DEVICE_INLINE uint32_t begin() const
        {
            return firstIdx;
        }

        HOST_DEVICE_INLINE uint32_t end() const
        {
            return stopIdx;
        }

        HOST_DEVICE_INLINE uint32_t last() const
        {
            return stopIdx == 0u ? 0u : stopIdx - 1u;
        }

        HOST_DEVICE_INLINE NdVector<Dim> beginCoordND() const
        {
            return acclib::math::linearToNdCoords(baseGridExtent, firstIdx);
        }

        HOST_DEVICE_INLINE NdVector<Dim> endCoordND() const
        {
            return acclib::math::linearToNdCoords(baseGridExtent, stopIdx);
        }

        HOST_DEVICE_INLINE NdVector<Dim> lastCoordND() const
        {
            return acclib::math::linearToNdCoords(baseGridExtent, last());
        }

        HOST_DEVICE_INLINE NdVector<Dim> getTileCellIndex(NdVector<AXES1> const& blockIdx) const
        {
            auto const blockCoordNDim = acclib::math::linearToNdCoords(baseGridExtent, static_cast<int>(firstIdx + blockIdx.x()));
            return BaseDescription::getTileCellIndex(blockCoordNDim);
        }

        HOST_DEVICE_INLINE int linearTileIdx(NdVector<AXES1> const& blockIdx) const
        {
            return blockIdx.x();
        }

    private:
        HOST_INLINE void clampWindow()
        {
            baseGridExtent = BaseDescription::launchGridExtent();
            uint32_t const baseTilerLast = static_cast<uint32_t>(baseGridExtent.componentProduct());
            stopIdx = requestedEnd == uint32_t(-1) ? baseTilerLast : requestedEnd;
            stopIdx = std::min(stopIdx, baseTilerLast);
            firstIdx = std::min(callerStartIndex, stopIdx);
        }

        NdVector<Dim> baseGridExtent;
        uint32_t firstIdx = 0u;
        uint32_t stopIdx = 0u;
        uint32_t const callerStartIndex = 0u;
        uint32_t const requestedEnd = uint32_t(-1);
    };

    template<typename T_BaseTiler>
    HOST_INLINE auto makeRangeTiler(T_BaseTiler baseTiler, uint32_t begin = 0u, uint32_t end = uint32_t(-1))
    {
        return RangeTiling(baseTiler, begin, end);
    }

}
