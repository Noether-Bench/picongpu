
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class ExchangeSpanRecord
    {
    public:
        HOST_DEVICE_INLINE ExchangeSpanRecord() : startIdx(0), count(0)
        {
        }

        HOST_DEVICE_INLINE void setSpanStart(TYPE startIdx)
        {
            this->startIdx = startIdx;
        }

        HOST_DEVICE_INLINE void setSpanCount(TYPE count)
        {
            this->count = count;
        }

        HOST_DEVICE_INLINE void setTileCell(NdVector<DIM> tileCell)
        {
            this->tileCell = tileCell;
        }

        HOST_DEVICE_INLINE TYPE getSpanStart()
        {
            return startIdx;
        }

        HOST_DEVICE_INLINE TYPE taskCount()
        {
            return count;
        }

        HOST_DEVICE_INLINE NdVector<DIM> getTileCell()
        {
            return tileCell;
        }

    private:
        ACCLIB_ALIGN(tileCell, NdVector<DIM>);
        ACCLIB_ALIGN(startIdx, TYPE);
        ACCLIB_ALIGN(count, TYPE);
    };
}
