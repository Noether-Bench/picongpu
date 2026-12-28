

#pragma once

#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/particles/views/SliceView.hpp"

namespace acclib
{
    template<class TYPE, class VALUE>
    class AppendDataView : public DataAccessor<PitchedAccessor<VALUE, AXES1>>
    {
    public:
        HOST_DEVICE_INLINE AppendDataView(VALUE* data, TYPE* currentSize, NdVector<AXES1> offset = {})
            : DataAccessor<PitchedAccessor<VALUE, AXES1>>(
                  DataAccessor<PitchedAccessor<VALUE, AXES1>>{PitchedAccessor<VALUE, AXES1>(data)}.shift(offset))
            , currentSize(currentSize)
            , maxSize(0)
        {
        }

        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE ContiguousSliceView<VALUE> reserveN(T_Executor const& worker, T_ExecLevel const& hierarchy, TYPE count)
        {
            return ContiguousSliceView<VALUE>(this->m_ptr, NdVector<AXES1>(claimSlots(worker, hierarchy, count)));
        }

        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE void push(T_Executor const& worker, T_ExecLevel const& hierarchy, VALUE val)
        {
            (*this)[claimSlots(worker, hierarchy, TYPE(1))] = val;
        }

    protected:
        template<typename T_Executor, typename T_ExecLevel>
        HOST_DEVICE_INLINE TYPE claimSlots(T_Executor const& worker, T_ExecLevel const& hierarchy, TYPE count)
        {
            return alpaka::atomicAdd(worker.getAccelerator(), currentSize, count, hierarchy);
        }

        ACCLIB_ALIGN(currentSize, TYPE*);
        ACCLIB_ALIGN(maxSize, TYPE);
    };
}
