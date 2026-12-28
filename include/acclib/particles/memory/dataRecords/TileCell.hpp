
#pragma once

#include "acclib/types.hpp"

#include "acclib/math/vector/compile-time/Vector.hpp"

namespace acclib
{
    template<typename T_PageType, typename T_TileSize>
    class TileCell
    {
    public:
        using TileCellSize = T_TileSize;

        HOST_DEVICE_INLINE TileCell() : firstPagePtr(nullptr), lastPagePtr(nullptr)
        {
        }

        HOST_DEVICE_INLINE T_PageType* FirstPagePtr()
        {
            return firstPagePtr;
        }

        HOST_DEVICE_INLINE T_PageType* LastPagePtr()
        {
            return lastPagePtr;
        }

        HOST_DEVICE_INLINE T_PageType* FirstPagePtr() const
        {
            return firstPagePtr;
        }

        HOST_DEVICE_INLINE T_PageType* LastPagePtr() const
        {
            return lastPagePtr;
        }

        HOST_DEVICE_INLINE bool needsShift() const
        {
            return needsShiftFlag;
        }

        HOST_DEVICE_INLINE void markForShift()
        {
            needsShiftFlag = true;
        }

        HOST_DEVICE_INLINE void clearShiftMark()
        {
            needsShiftFlag = false;
        }

        HOST_DEVICE_INLINE uint32_t getSizeLastPage() const
        {
            return lastPageFill(numPtcls);
        }

        HOST_DEVICE_INLINE uint32_t getParticleTotal() const
        {
            return numPtcls;
        }

        HOST_DEVICE_INLINE void setParticleTotal(uint32_t const size)
        {
            numPtcls = size;
        }

    private:
        HOST_DEVICE_INLINE static uint32_t lastPageFill(uint32_t const total)
        {
            constexpr uint32_t pageCapacity = T_PageType::pageCapacity;

            if(total == 0u)
                return 0u;
            uint32_t const remainder = total % pageCapacity;
            return remainder == 0u ? pageCapacity : remainder;
        }

    public:
        ACCLIB_ALIGN(firstPagePtr, T_PageType*);
        ACCLIB_ALIGN(lastPagePtr, T_PageType*);

    private:
        ACCLIB_ALIGN(numPtcls, uint32_t) { 0 };
        ACCLIB_ALIGN(needsShiftFlag, bool) { false };
    };

}
