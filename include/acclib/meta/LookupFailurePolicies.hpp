
#pragma once

#include "acclib/static_assert.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace faultPolicies
    {
        struct ReturnValue
        {
            template<typename T_TypeSequence, typename T_Value>
            struct apply
            {
                using type = T_Value;
            };
        };

    }

    namespace faultPolicies
    {
        template<typename T_CallResult = void>
        struct ReturnType
        {
            template<typename T_TypeSequence, typename T_Value>
            struct apply
            {
                using type = T_CallResult;
            };
        };

    }

    namespace faultPolicies
    {
        struct ThrowMissingValue
        {
            template<typename T_TypeSequence, typename T_Value>
            struct apply
            {
                ACCLIB_CASSERT_MSG_TYPE(value_not_found_in_list, T_Value, false && (sizeof(T_TypeSequence) != 0));
                using type = boost::mpl::void_;
            };
        };

    }
}
