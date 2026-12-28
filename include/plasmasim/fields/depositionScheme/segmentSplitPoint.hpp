
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim::currentDeposit
{
    namespace detail
    {
        //! shapes of even support: a point is assigned to the cell holding it, a segment is split on the cell
        //! boundary it crosses
        template<bool isEvenWidth>
        struct SegmentSplit
        {
            DEVICE_INLINE static int assignmentCell(scalar_X const x)
            {
                using namespace acclib;
                return math::floor(x);
            }

            DEVICE_INLINE static scalar_X boundary(int const i_1, int const i_2)
            {
                using namespace acclib;
                return math::max(i_1, i_2);
            }
        };

        //! shapes of odd support: a point is assigned to its nearest grid node, a segment is split half way
        //! between the two nodes
        template<>
        struct SegmentSplit<false>
        {
            DEVICE_INLINE static int assignmentCell(scalar_X const x)
            {
                return acclib::math::floor_to_int(x + scalar_X(0.5));
            }

            DEVICE_INLINE static scalar_X boundary(int const i_1, int const i_2)
            {
                return scalar_X(i_1 + i_2) / scalar_X(2.0);
            }
        };
    }

    template<bool isEvenWidth>
    DEVICE_INLINE scalar_X segmentSplitPoint(scalar_X const x_1, scalar_X const x_2, int& i_1, int& i_2)
    {
        using Split = detail::SegmentSplit<isEvenWidth>;
        i_1 = Split::assignmentCell(x_1);
        i_2 = Split::assignmentCell(x_2);

        return i_1 == i_2 ? x_2 : Split::boundary(i_1, i_2);
    }
}
