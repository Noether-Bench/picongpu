
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"

namespace acclib
{
    namespace algorithms
    {
        namespace precisionConvert
        {
            template<typename ConvertedType, typename Type>
            struct TypeConvert
            {
                using result = ConvertedType;

                constexpr result operator()(Type const& value) const
                {
                    return static_cast<result>(value);
                }
            };

            template<typename ConvertedType, typename Type>
            constexpr typename TypeConvert<ConvertedType, Type>::result precisionConvert(Type const& value)
            {
                return TypeConvert<ConvertedType, Type>()(value);
            }

        }
    }
}
