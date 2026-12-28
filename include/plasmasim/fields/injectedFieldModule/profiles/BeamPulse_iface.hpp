
#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"

namespace plasmasim::fields::injectedFieldModule::profiles
{
    namespace defaults
    {
        struct BeamPulseParam : public ProfileSettings
        {
            static constexpr scalar_64 WAIST_AXIS_1_SI = 5.0e-6 / 1.17741;
            static constexpr scalar_64 WAIST_AXIS_2_SI = WAIST_AXIS_1_SI;

            static constexpr scalar_64 WINDOW_FACTOR = 20.0;


            static constexpr uint32_t maxLaguerreMode = 0;
            static constexpr auto laguerreAmplitudes = vecN_X<maxLaguerreMode + 1>(1.0);
            static constexpr auto laguerrePhaseShifts = vecN_X<maxLaguerreMode + 1>(0.0);

        };
    }

    template<typename T_LogParam>
    struct BeamPulseEnvelope;

    template<typename T_EnvelopeFunctor>
    struct CustomEnvelope;


    template<
        typename T_Settings = defaults::BeamPulseParam,
        typename T_TemporalEnvelope = BeamPulseEnvelope<T_Settings>>
    struct BeamPulse;
}
