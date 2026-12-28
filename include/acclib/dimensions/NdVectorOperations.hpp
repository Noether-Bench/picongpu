
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<unsigned DIM>
    class NdVectorOperations
    {
    public:
        HOST_DEVICE_INLINE static NdVector<DIM - 1> reduce(NdVector<DIM> ds, uint32_t ex);

        HOST_DEVICE_INLINE static NdVector<DIM + 1> extend(
            NdVector<DIM> ds,
            uint32_t ex,
            NdVector<DIM + 1> target,
            NdVector<DIM + 1> offset);
    };

    template<>
    class NdVectorOperations<AXES1>
    {
    public:
        HOST_DEVICE_INLINE static NdVector<AXES2> extend(
            NdVector<AXES1> ds,
            uint32_t ex,
            NdVector<AXES2> target,
            NdVector<AXES2> offset)
        {
            NdVector<AXES2> directions = Mask::getNeighbourOffsets<AXES2>(ex);

            NdVector<AXES2> result(ds[0], ds[0]);

            if(directions.x() == 1)
            {
                result.x() = target.x() - offset.x() - 1;
            }

            if(directions.x() == -1)
            {
                result.x() = offset.x();
            }

            if(directions.y() == 1)
            {
                result.y() = target.y() - offset.y() - 1;
            }

            if(directions.y() == -1)
            {
                result.y() = offset.y();
            }

            return result;
        }
    };

    template<>
    class NdVectorOperations<AXES2>
    {
    public:
        HOST_DEVICE_INLINE static NdVector<AXES1> reduce(NdVector<AXES2> ds, uint32_t ex)
        {
            NdVector<AXES2> directions = Mask::getNeighbourOffsets<AXES2>(ex);

            if(directions.x() != 0)
                return NdVector<AXES1>(ds.y());

            if(directions.y() != 0)
                return NdVector<AXES1>(ds.x());

            return NdVector<AXES1>(0);
        }

        HOST_DEVICE_INLINE static NdVector<AXES3> extend(
            NdVector<AXES2> ds,
            uint32_t ex,
            NdVector<AXES3> target,
            NdVector<AXES3> offset)
        {
            NdVector<AXES3> directions = Mask::getNeighbourOffsets<AXES3>(ex);

            NdVector<AXES3> result;

            uint32_t const x_axis(0);
            uint32_t const z_axis(1);
            uint32_t y_axis(1);

            switch(directions.x())
            {
            case 1:
                result.x() = target.x() - offset.x() - 1;
                y_axis = 0;
                break;
            case -1:
                result.x() = offset.x();
                y_axis = 0;
                break;
            case 0:
                result.x() = ds[x_axis];
                break;
            }

            switch(directions.z())
            {
            case 1:
                result.z() = target.z() - offset.z() - 1;
                break;
            case -1:
                result.z() = offset.z();
                break;
            case 0:
                result.z() = ds[z_axis];
                break;
            }

            switch(directions.y())
            {
            case 1:
                result.y() = target.y() - offset.y() - 1;
                break;
            case -1:
                result.y() = offset.y();
                break;
            case 0:
                if(y_axis == 0)
                    result.y() = ds.x();
                else
                    result.y() = ds.y();
                break;
            }

            return result;
        }
    };

    template<>
    class NdVectorOperations<AXES3>
    {
    public:
        HOST_DEVICE_INLINE static NdVector<AXES2> reduce(NdVector<AXES3> ds, uint32_t ex)
        {
            NdVector<AXES3> directions = Mask::getNeighbourOffsets<AXES3>(ex);

            if(directions.x() != 0)
                return NdVector<AXES2>(ds.y(), ds.z());

            if(directions.z() != 0)
                return NdVector<AXES2>(ds.x(), ds.y());

            if(directions.y() != 0)
                return NdVector<AXES2>(ds.x(), ds.z());


            return NdVector<AXES2>(0, 0);
        }
    };
}
