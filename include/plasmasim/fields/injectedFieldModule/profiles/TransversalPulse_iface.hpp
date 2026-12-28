
#pragma once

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
                    struct TransversalPulseParam : public ProfileSettings
                    {
                        static constexpr scalar_64 PLATEAU_TIME_SI
                            = 7.0 * LASER_WAVELENGTH_SI / ::plasmasim::sim.si.getLightVelocity();

                        static constexpr scalar_64 WAIST_AXIS_1_SI = 4.246e-6;
                        static constexpr scalar_64 WAIST_AXIS_2_SI = WAIST_AXIS_1_SI;

                        static constexpr scalar_64 WINDOW_FACTOR = 20.0;
                    };
                }

                template<typename T_Settings = defaults::TransversalPulseParam>
                struct TransversalPulseProfile;
            }
        }
    }
}
