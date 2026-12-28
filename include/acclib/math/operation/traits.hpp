
#pragma once

namespace acclib::math::operation::traits
{

    template<typename T_Combiner>
    struct AtomicOpTypeOf;

    template<typename T_Combiner>
    using AtomicOpTypeOf_t = typename AtomicOpTypeOf<T_Combiner>::type;

    template<typename T_Combiner, typename T_Value>
    struct IdentityElement;

    template<typename T_Combiner, typename T_Value>
    inline constexpr T_Value IdentityElement_v = IdentityElement<T_Combiner, T_Value>::value;


}
