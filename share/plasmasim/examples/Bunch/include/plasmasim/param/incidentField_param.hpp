

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            struct PlaneWaveSettings : public profiles::ProfileSettings
            {
                static constexpr scalar_64 LASER_WAVELENGTH_SI = 0.8e-6;

                static constexpr scalar_64 PLATEAU_TIME_SI
                    = 50.0 * LASER_WAVELENGTH_SI / ::plasmasim::sim.si.getLightVelocity();

                static constexpr scalar_64 RAMP_FACTOR = 10.3073;

                static constexpr scalar_64 UNITCONV_A0_to_PeakField_SI
                    = -2.0 * PI / LASER_WAVELENGTH_SI * ::plasmasim::sim.si.getLeptonMass()
                      * ::plasmasim::sim.si.getLightVelocity() * ::plasmasim::sim.si.getLightVelocity()
                      / ::plasmasim::sim.si.getElementaryCharge();

                static constexpr scalar_64 _A0 = 1.0;

                static constexpr scalar_64 PEAK_E_FIELD_SI = _A0 * UNITCONV_A0_to_PeakField_SI;

                static constexpr scalar_64 ENVELOPE_DURATION_SI = 2.65e-15;

                static constexpr scalar_X INITIAL_PHASE = 0.0_X;

                static constexpr scalar_64 HEADING_X = 0.0;
                static constexpr scalar_64 HEADING_Y = 1.0;
                static constexpr scalar_64 HEADING_Z = 0.0;

                static constexpr scalar_64 FOCAL_POINT_X_SI = 0.0;
                static constexpr scalar_64 FOCAL_POINT_Y_SI = 0.0;
                static constexpr scalar_64 FOCAL_POINT_Z_SI = 0.0;

                static constexpr PolarisationKind PolarisationMode = PolarisationKind::Linear;

                static constexpr scalar_64 POLARISATION_VECTOR_X = 1.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Y = 0.0;
                static constexpr scalar_64 POLARISATION_VECTOR_Z = 0.0;

            };

            using XLow = profiles::None;
            using XHigh = profiles::None;
            using YLow = profiles::FlatWavefront<PlaneWaveSettings>;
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
