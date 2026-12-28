
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"

namespace acclib
{
    namespace filter
    {
        namespace operators
        {
            struct And
            {
                template<typename T_Operand>
                HOST_DEVICE_INLINE bool operator()(T_Operand const a) const
                {
                    return a;
                }

                template<typename T_Operand1, typename... T_Args>
                HOST_DEVICE_INLINE bool operator()(T_Operand1 const a, T_Args const... args) const
                {
                    return a && And{}(args...);
                }
            };

        }
    }
}
