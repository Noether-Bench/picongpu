

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

#ifndef PARAM_NORM_AMPLITUDE
#    define PARAM_NORM_AMPLITUDE 8.0
#endif

#ifndef PARAM_CARRIER_LENGTH_SI
#    define PARAM_CARRIER_LENGTH_SI 0.8e-6
#endif

#ifndef PARAM_PULSE_ENVELOPE_TIME_SI
#    define PARAM_PULSE_ENVELOPE_TIME_SI 5.e-15
#endif


namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            struct PulseShapeBaseParams : public profiles::ProfileSettings
            {
                static constexpr scalar_64 LASER_WAVELENGTH_SI = PARAM_CARRIER_LENGTH_SI;

                static constexpr scalar_64 UNITCONV_A0_to_PeakField_SI
                    = -2.0 * PI / LASER_WAVELENGTH_SI * ::plasmasim::sim.si.getLeptonMass()
                      * ::plasmasim::sim.si.getLightVelocity() * ::plasmasim::sim.si.getLightVelocity()
                      / ::plasmasim::sim.si.getElementaryCharge();

                static constexpr scalar_64 _A0 = PARAM_NORM_AMPLITUDE;

                static constexpr scalar_64 PEAK_E_FIELD_SI = _A0 * UNITCONV_A0_to_PeakField_SI;

                static constexpr scalar_64 ENVELOPE_DURATION_SI = PARAM_PULSE_ENVELOPE_TIME_SI;

                static constexpr scalar_X INITIAL_PHASE = 0.0_X;

                static constexpr scalar_64 HEADING_X = 0.0;
                static constexpr scalar_64 HEADING_Y = 1.0;
                static constexpr scalar_64 HEADING_Z = 0.0;

                static constexpr scalar_64 FOCAL_POINT_X_SI = 0.0;
                static constexpr scalar_64 FOCAL_POINT_Y_SI = 4.62e-5;
                static constexpr scalar_64 FOCAL_POINT_Z_SI = 0.0;

                static constexpr Origin FOCAL_ORIGIN_X = Origin::Center;
                static constexpr Origin FOCAL_ORIGIN_Z = Origin::Center;

                static constexpr PolarisationKind PolarisationMode = PolarisationKind::Linear;

                static constexpr scalar_64 POLARISATION_VECTOR_X = 1.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Y = 0.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Z = 0.0;
            };

            struct BeamPulseParam : public PulseShapeBaseParams
            {
                static constexpr scalar_64 WAIST_SI = 5.0e-6 / 1.17741;

                static constexpr scalar_64 WINDOW_FACTOR = 15.0;

                static constexpr uint32_t maxLaguerreMode = 0;
                static constexpr auto laguerreAmplitudes = vecN_X<maxLaguerreMode + 1>(1.0);
                static constexpr auto laguerrePhaseShifts = vecN_X<maxLaguerreMode + 1>(0.0);

            };

            using PulseShapeProfile = profiles::BeamPulse<BeamPulseParam>;

            using XLow = profiles::None;
            using XHigh = profiles::None;
            using YLow = PulseShapeProfile;
            using YHigh = profiles::None;
            using ZLow = profiles::None;
            using ZHigh = profiles::None;

            constexpr int32_t SURFACE_OFFSETS[3][2] = {
                {16, -16},
                {16, -16},
                {16, -16}
            };

        }
    }
}
