
#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/Traits.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                namespace defaults
                {
                    struct FlatWavefrontParam : public ProfileSettings
                    {
                        static constexpr scalar_64 PLATEAU_TIME_SI = 13.34e-15;

                        static constexpr scalar_64 RAMP_FACTOR = 10.3073;
                    };
                }

                template<typename T_Settings = defaults::FlatWavefrontParam>
                struct FlatWavefront;

                template<typename T_Settings>
                struct ContiguousSurfaceTrait<FlatWavefront<T_Settings>>
                {
                    static constexpr bool value = true;
                };
            }
        }
    }
}
