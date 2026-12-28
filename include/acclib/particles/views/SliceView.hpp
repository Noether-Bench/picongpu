
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/particles/page_types.hpp"

namespace acclib
{
    template<class TYPE>
    class LinearDataView : public DataAccessor<PitchedAccessor<TYPE, AXES1>>
    {
    public:
        using BaseType = DataAccessor<PitchedAccessor<TYPE, 1U>>;
        using type = TYPE;

        HOST_DEVICE_INLINE LinearDataView(TYPE* pointer, NdVector<AXES1> const& offset = {})
            : BaseType(BaseType(PitchedAccessor<TYPE, AXES1>(pointer)).shift(offset))
        {
        }

        HOST_DEVICE_INLINE LinearDataView() = default;
    };

    template<class TYPE>
    class ContiguousSliceView : public LinearDataView<TYPE>
    {
    public:
        using BaseType = LinearDataView<TYPE>;

        HOST_DEVICE_INLINE ContiguousSliceView(TYPE* pointer, NdVector<AXES1> const& offset = NdVector<AXES1>(0), uint32_t size = 0)
            : BaseType(pointer, offset)
            , size(size)
        {
        }

        HOST_DEVICE_INLINE int getSize()
        {
            return size;
        }

        HOST_DEVICE_INLINE ContiguousSliceView() = default;


    protected:
        ACCLIB_ALIGN(size, size_t);
    };


}
