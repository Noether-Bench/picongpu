

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

#ifndef PARAM_BEAM_KIND
#    define PARAM_BEAM_KIND PlaneWaveSource
#endif

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            struct PlaneWaveSettings : public profiles::ProfileSettings
            {
                static constexpr scalar_64 LASER_WAVELENGTH_SI = 0.8e-6;

                static constexpr scalar_64 PLATEAU_TIME_SI = 0.0;

                static constexpr scalar_64 RAMP_FACTOR = 1.5 * 2.354820045;

                static constexpr scalar_64 UNITCONV_A0_to_PeakField_SI
                    = -2.0 * PI / LASER_WAVELENGTH_SI * ::plasmasim::sim.si.getLeptonMass()
                      * ::plasmasim::sim.si.getLightVelocity() * ::plasmasim::sim.si.getLightVelocity()
                      / ::plasmasim::sim.si.getElementaryCharge();

                static constexpr scalar_64 _A0 = 5.0;

                static constexpr scalar_64 PEAK_E_FIELD_SI = _A0 * UNITCONV_A0_to_PeakField_SI;

                static constexpr scalar_64 ENVELOPE_DURATION_SI = 25.0e-15 / 2.354820045;

                static constexpr scalar_X INITIAL_PHASE = 0.0_X;

                static constexpr scalar_64 HEADING_X = 0.0;
                static constexpr scalar_64 HEADING_Y = 1.0;
                static constexpr scalar_64 HEADING_Z = 0.0;

                static constexpr scalar_64 FOCAL_POINT_X_SI = 0.0;
                static constexpr scalar_64 FOCAL_POINT_Y_SI = 0.0;
                static constexpr scalar_64 FOCAL_POINT_Z_SI = 0.0;

                static constexpr Origin FOCAL_ORIGIN_X = Origin::Center;
                static constexpr Origin FOCAL_ORIGIN_Z = Origin::Center;

                static constexpr PolarisationKind PolarisationMode = PolarisationKind::Linear;

                static constexpr scalar_64 POLARISATION_VECTOR_X = 1.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Y = 0.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Z = 0.0;

            };

            using PlaneWaveSource = profiles::FlatWavefront<PlaneWaveSettings>;

            struct BeamPulseParam : public PlaneWaveSettings
            {
                static constexpr scalar_64 WAIST_SI = 5.0e-6 / 1.17741;

                static constexpr scalar_64 WINDOW_FACTOR = 15.0;

                static constexpr uint32_t maxLaguerreMode = 0;
                static constexpr auto laguerreAmplitudes = vecN_X<maxLaguerreMode + 1>(1.0);
                static constexpr auto laguerrePhaseShifts = vecN_X<maxLaguerreMode + 1>(0.0);

            };

            using GaussianPulseSource = profiles::BeamPulse<BeamPulseParam>;

            struct UserEnvelopeFunctor
            {
                HOST_DEVICE_INLINE scalar_X operator()(scalar_64 const& pulse_time_SI)
                {
                    constexpr scalar_64 ENVELOPE_DURATION_SI = 25.0e-15 / 2.354820045;
                    constexpr scalar_64 WINDOW_FACTOR = 15.0;
                    auto const time = pulse_time_SI - 0.5 * WINDOW_FACTOR * ENVELOPE_DURATION_SI;
                    auto const exponent = time / (2.0 * ENVELOPE_DURATION_SI);
                    return precisionConvert<scalar_X>(math::exp(-exponent * exponent));
                }
            };

            using GaussianPulseUserEnvelope
                = profiles::BeamPulse<BeamPulseParam, profiles::CustomEnvelope<UserEnvelopeFunctor>>;

            using XLow = profiles::None;
            using XHigh = profiles::None;
            using YLow = PARAM_BEAM_KIND;
            using YHigh = profiles::None;
            using ZLow = profiles::None;
            using ZHigh = profiles::None;

            constexpr int32_t SURFACE_OFFSETS[3][2] = {
                {0, -1},
                {16, -16},
                {0, -1}
            };

        }
    }
}
