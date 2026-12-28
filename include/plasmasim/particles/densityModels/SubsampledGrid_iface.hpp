
#pragma once

#include <acclib/static_assert.hpp>

namespace plasmasim
{
    namespace speciesProfiles
    {
        template<typename T_StrideCells>
        struct SubsampledGridImpl
        {
            ACCLIB_CASSERT_MSG_TYPE(
                __Density_Profile_SubsampledGridImpl_expects_a_compile_time_UInt32,
                T_StrideCells,
                false && sizeof(T_StrideCells) != 0);
        };

    }
}
