
#pragma once

#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/particles/views/AppendView.hpp"
#include "acclib/particles/views/SliceView.hpp"
#include "acclib/particles/memory/dataRecords/ExchangeSpanRecord.hpp"

namespace acclib
{
    template<class TYPE, class VALUE, unsigned DIM>
    class ExchangePutBox : public DataAccessor<PitchedAccessor<VALUE, AXES1>>
    {
    public:
        using PutType = ExchangeSpanRecord<TYPE, DIM>;

        HOST_DEVICE_INLINE ExchangePutBox(
            VALUE* data,
            TYPE* pushedParticleTally,
            TYPE maxSize,
            AppendDataView<TYPE, PutType> reserveIndexView)
            : DataAccessor<PitchedAccessor<VALUE, AXES1>>(PitchedAccessor<VALUE, AXES1>(data))
            , m_reserveIndexView(reserveIndexView)
            , m_ptclCount(pushedParticleTally)
            , m_exchangeLimit(maxSize)
        {
        }

        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE ContiguousSliceView<VALUE> reserveN(
            T_Executor const& worker,
            T_ExecLevel const& hierarchy,
            TYPE count,
            NdVector<DIM> const& tileCell)
        {
            TYPE oldSize;
            if(!claimSlots(worker, hierarchy, count, oldSize))
                return ContiguousSliceView<VALUE>(nullptr, NdVector<AXES1>(0), 0);

            recordSpan(worker, hierarchy, tileCell, oldSize, count);
            return ContiguousSliceView<VALUE>(this->m_ptr, NdVector<AXES1>(oldSize), count);
        }

    private:
        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE bool claimSlots(
            T_Executor const& worker,
            T_ExecLevel const& hierarchy,
            TYPE& count,
            TYPE& oldSize)
        {
            oldSize = alpaka::atomicAdd(worker.getAccelerator(), m_ptclCount, count, hierarchy);
            if(oldSize + count <= m_exchangeLimit)
                return true;

            alpaka::atomicExch(worker.getAccelerator(), m_ptclCount, m_exchangeLimit, hierarchy);
            if(oldSize >= m_exchangeLimit)
                return false;
            count = m_exchangeLimit - oldSize;
            return true;
        }

        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE void recordSpan(
            T_Executor const& worker,
            T_ExecLevel const& hierarchy,
            NdVector<DIM> const& tileCell,
            TYPE spanStart,
            TYPE spanCount)
        {
            ContiguousSliceView<PutType> entry = m_reserveIndexView.reserveN(worker, hierarchy, 1);
            entry[0].setTileCell(tileCell);
            entry[0].setSpanCount(spanCount);
            entry[0].setSpanStart(spanStart);
        }


    protected:
        ACCLIB_ALIGN8(m_reserveIndexView, AppendDataView<TYPE, PutType>);
        ACCLIB_ALIGN(m_ptclCount, TYPE*);
        ACCLIB_ALIGN(m_exchangeLimit, TYPE);
    };

}
