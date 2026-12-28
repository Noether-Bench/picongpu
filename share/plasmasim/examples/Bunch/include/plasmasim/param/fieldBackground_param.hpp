
#pragma once

#if PARAM_TILTWAVETIGHT == 1
#    include "plasmasim/fields/background/templates/tightTiltPulse/TiltPulseTight.hpp"
#else
#    include "plasmasim/fields/background/templates/TILTWAVE/TILTWAVE.hpp"
#endif

#ifndef PARAM_BACKGROUND_AFFECTS_PUSH
#    define PARAM_BACKGROUND_AFFECTS_PUSH false
#endif

namespace plasmasim
{
    class ExternalFieldE
    {
    public:
        static constexpr bool AffectsParticlePush = PARAM_BACKGROUND_AFFECTS_PUSH;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

#if PARAM_TILTWAVETIGHT == 1
        const templates::tightTiltPulse::TiltWaveElectricField tiltwaveFieldE;
#else
        const templates::twts::TiltWaveElectricField tiltwaveFieldE;
#endif

        HOST_INLINE ExternalFieldE(vec3_64 const siFieldUnits)
            : m_fieldUnit(siFieldUnits)
            , tiltwaveFieldE(
                  30.0e-6,
                  0.8e-6,
                  10.0e-15 / 2.3548200450309493820231386529194,
                  5.0e-6,
#if PARAM_TILTWAVETIGHT == 0
                  0.01,
#endif
                  60. * (PI / 180.),
                  1.0,
                  39.3e-6 / sim.si.getLightVelocity(),
#if PARAM_TILTWAVETIGHT == 1
                  0.0,
#endif
                  false)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldE(ExternalFieldE const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            constexpr scalar_64 LASER_WAVELENGTH_SI = 0.8e-6;

            constexpr scalar_64 UNITCONV_A0_to_PeakField_SI = -2.0 * PI / LASER_WAVELENGTH_SI * sim.si.getLeptonMass()
                                                             * sim.si.getLightVelocity() * sim.si.getLightVelocity()
                                                             / sim.si.getElementaryCharge();


            constexpr scalar_64 _A0 = 1.0;

            vec3_64 const invFieldUnit = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);

            vec3_X const fieldAmplitude
                = precisionConvert<scalar_X>(scalar_64(_A0 * UNITCONV_A0_to_PeakField_SI) * invFieldUnit);

            return fieldAmplitude * tiltwaveFieldE(tileCellCoord, currentStep);
        }
    };

    class ExternalFieldB
    {
    public:
        static constexpr bool AffectsParticlePush = PARAM_BACKGROUND_AFFECTS_PUSH;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

#if PARAM_TILTWAVETIGHT == 1
        const templates::tightTiltPulse::TiltWaveMagneticField tiltwaveFieldB;
#else
        const templates::twts::TiltWaveMagneticField tiltwaveFieldB;
#endif

        HOST_INLINE ExternalFieldB(const vec3_64 siFieldUnits)
            : m_fieldUnit(siFieldUnits)
            , tiltwaveFieldB(
                  30.0e-6,
                  0.8e-6,
                  10.0e-15 / 2.3548200450309493820231386529194,
                  5.0e-6,
#if PARAM_TILTWAVETIGHT == 0
                  0.01,
#endif
                  60. * (PI / 180.),
                  1.0,
                  39.3e-6 / sim.si.getLightVelocity(),
#if PARAM_TILTWAVETIGHT == 1
                  0.0,
#endif
                  false)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldB(ExternalFieldB const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            constexpr scalar_64 LASER_WAVELENGTH_SI = 0.8e-6;

            constexpr scalar_64 UNITCONV_A0_to_PeakField_SI = -2.0 * PI / LASER_WAVELENGTH_SI * sim.si.getLeptonMass()
                                                             * sim.si.getLightVelocity() * sim.si.getLightVelocity()
                                                             / sim.si.getElementaryCharge();


            constexpr scalar_64 _A0 = 1.0;

            vec3_64 const invFieldUnit = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);

            vec3_X const fieldAmplitude
                = precisionConvert<scalar_X>(scalar_64(_A0 * UNITCONV_A0_to_PeakField_SI) * invFieldUnit);

            return fieldAmplitude * tiltwaveFieldB(tileCellCoord, currentStep);
        }
    };

    class ExternalCurrentJ
    {
    public:
        static constexpr bool activated = false;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        HOST_INLINE ExternalCurrentJ(vec3_64 const siFieldUnits) : m_fieldUnit(siFieldUnits)
        {
        }

        HOST_DEVICE_INLINE ExternalCurrentJ(ExternalCurrentJ const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            return vec3_X(0.0, 0.0, 0.0);
        }
    };

}
