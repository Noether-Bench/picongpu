
#pragma once

namespace plasmasim::fields::injectedFieldModule::profiles
{
    template<typename T_UserProfile>
    struct ContiguousSurfaceTrait
    {
        static constexpr bool value = false;
    };

    template<typename T_UserProfile>
    constexpr bool periodicTransverseSurfaceContiguous
        = ContiguousSurfaceTrait<T_UserProfile>::value;

}
