
#pragma once

namespace acclib
{
    namespace traits
    {
        template<typename T>
        struct ElementTypeOf
        {
            using ValueType = typename T::ValueType;
        };
    }

    namespace traits
    {
        template<typename Type>
        struct ElementTypeOf<Type*>
        {
            using ValueType = Type;
        };
    }
}
