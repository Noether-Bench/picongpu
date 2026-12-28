
#pragma once

#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/particles/views/SliceView.hpp"
#include "acclib/particles/memory/dataRecords/ExchangeSpanRecord.hpp"

namespace acclib
{
    template<class TYPE, class VALUE, unsigned DIM>
    class ExchangeTakeBox : public DataAccessor<PitchedAccessor<VALUE, AXES1>>
    {
    public:
        using TakeType = ExchangeSpanRecord<TYPE, DIM>;

        HOST_DEVICE_INLINE ExchangeTakeBox(
            DataAccessor<PitchedAccessor<VALUE, AXES1>> data,
            DataAccessor<PitchedAccessor<TakeType, AXES1>> takeIndexView)
            : DataAccessor<PitchedAccessor<VALUE, AXES1>>(data)
            , takeIndexView(takeIndexView)
        {
        }

        HOST_DEVICE_INLINE
        ContiguousSliceView<VALUE> get(NdVector<DIM>& tileCell, TYPE idx)
        {
            TakeType span = takeIndexView[idx];

            tileCell = span.getTileCell();
            return ContiguousSliceView<VALUE>(this->m_ptr, NdVector<AXES1>(span.getSpanStart()), span.taskCount());
        }

    protected:
        ACCLIB_ALIGN8(takeIndexView, DataAccessor<PitchedAccessor<TakeType, AXES1>>);
    };

}
