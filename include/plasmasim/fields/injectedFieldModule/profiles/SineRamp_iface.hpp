
#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"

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
                    struct SineRampParam : public ProfileSettings
                    {
                        static constexpr scalar_64 WAIST_AXIS_1_SI = 4.246e-6;
                        static constexpr scalar_64 WAIST_AXIS_2_SI = WAIST_AXIS_1_SI;
                    };
                }

                template<typename T_Settings = defaults::SineRampParam>
                struct SineRamp;
            }
        }
    }
}
