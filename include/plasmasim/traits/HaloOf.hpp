
#pragma once

namespace plasmasim
{
    namespace traits
    {
        template<typename T_Scheme, typename T_MarginScope = void>
        struct HaloOf
        {
            using LowerHalo = typename T_Scheme::LowerHalo;
            using UpperHalo = typename T_Scheme::UpperHalo;
        };

        template<typename T_Scheme, typename T_MarginScope = void>
        struct LowerExtentOf
        {
            using type = typename plasmasim::traits::HaloOf<T_Scheme, T_MarginScope>::LowerHalo;
        };

        template<typename T_Scheme, typename T_MarginScope = void>
        struct UpperExtentOf
        {
            using type = typename plasmasim::traits::HaloOf<T_Scheme, T_MarginScope>::UpperHalo;
        };

    }
}
