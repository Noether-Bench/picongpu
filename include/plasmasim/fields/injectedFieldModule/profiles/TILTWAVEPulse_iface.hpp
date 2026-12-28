
#pragma once

#include "plasmasim/fields/background/templates/tightTiltPulse/TiltPulseTight.hpp"

#ifndef PARAM_PER_COMPONENT
#    define PARAM_PER_COMPONENT 1
#endif

namespace plasmasim::fields::injectedFieldModule
{
    namespace profiles
    {
        struct window
        {
            HOST_DEVICE_INLINE static scalar_X smoothWindow(
                scalar_X const currentStep,
                scalar_X const windowFirstStep,
                scalar_X const windowLastStep,
                scalar_X const length)
            {
                constexpr scalar_X a0 = 0.3635819;
                constexpr scalar_X a1 = 0.4891775;
                constexpr scalar_X a2 = 0.1365995;
                constexpr scalar_X a3 = 0.0106411;
                if(length <= 0.0)
                {
                    return scalar_X(1.0);
                }
                scalar_X const stepsAfterStart = currentStep - windowFirstStep;
                scalar_X const stepsBeforeEnd = windowLastStep - currentStep;
                if((stepsAfterStart < 0) || (stepsBeforeEnd < 0))
                {
                    return scalar_X(0.0);
                }
                else if((stepsAfterStart >= 0) && (stepsAfterStart <= length))
                {
                    return a0 - a1 * math::cos(scalar_X(2.0) * PI * stepsAfterStart / length / scalar_X(2.0))
                           + a2 * math::cos(scalar_X(4.0) * PI * stepsAfterStart / length / scalar_X(2.0))
                           - a3 * math::cos(scalar_X(6.0) * PI * stepsAfterStart / length / scalar_X(2.0));
                }
                else if((windowLastStep >= windowFirstStep) && (stepsBeforeEnd >= 0) && (stepsBeforeEnd <= length))
                {
                    return a0 - a1 * math::cos(scalar_X(2.0) * PI * stepsBeforeEnd / length / scalar_X(2.0))
                           + a2 * math::cos(scalar_X(4.0) * PI * stepsBeforeEnd / length / scalar_X(2.0))
                           - a3 * math::cos(scalar_X(6.0) * PI * stepsBeforeEnd / length / scalar_X(2.0));
                }
                return scalar_X(1.0);
            }
        };

        template<typename T_Settings>
        struct TILTWAVEFunctorInjectedE
        {
        public:
            scalar_X const m_currentStep;
            ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);
            templates::tightTiltPulse::TiltWaveElectricField const tiltwaveFieldE;

            HOST_INLINE TILTWAVEFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                : m_currentStep(currentStep)
                , m_fieldUnit(siFieldUnits)
                , tiltwaveFieldE(
                      T_Settings::BEAM_CENTER_Y_SI,
                      T_Settings::LASER_WAVELENGTH_SI,
                      T_Settings::ENVELOPE_DURATION_SI,
                      T_Settings::WAIST_SI,
                      T_Settings::PHI,
                      T_Settings::GROUP_VELOCITY_RATIO,
                      T_Settings::ARRIVAL_DELAY,
                      T_Settings::AUTO_ARRIVAL_DELAY,
                      T_Settings::FOCAL_PLANE_Z_SI,
                      T_Settings::PolarizationKind)
            {
            }

            HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
            {
                vec3_64 const invFieldUnit
                    = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);
                vec3_X const fieldAmplitude = precisionConvert<scalar_X>(T_Settings::PEAK_E_FIELD_SI * invFieldUnit);
                return window::smoothWindow(
                           m_currentStep,
                           T_Settings::windowBegin,
                           T_Settings::windowLimit,
                           T_Settings::windowSpan)
                       * fieldAmplitude * tiltwaveFieldE(gridPositionCells, m_currentStep);
            }

#if PARAM_PER_COMPONENT
            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE scalar_X fieldComponentAt(vecD_X const& gridPositionCells) const
            {
                scalar_64 const invFieldUnit = 1.0 / m_fieldUnit[T_componentIdx];
                scalar_X const fieldAmplitude = precisionConvert<scalar_X>(T_Settings::PEAK_E_FIELD_SI * invFieldUnit);
                return window::smoothWindow(
                           m_currentStep,
                           T_Settings::windowBegin,
                           T_Settings::windowLimit,
                           T_Settings::windowSpan)
                       * fieldAmplitude * tiltwaveFieldE.fieldComponentAt<T_componentIdx>(gridPositionCells, m_currentStep);
            }
#endif
        };

        template<typename T_Settings>
        struct TILTWAVEFunctorInjectedB
        {
        public:
            scalar_X const m_currentStep;
            ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);
            templates::tightTiltPulse::TiltWaveMagneticField tiltwaveFieldB;

            HOST_INLINE TILTWAVEFunctorInjectedB(scalar_X const currentStep, vec3_64 const siFieldUnits)
                : m_currentStep(currentStep)
                , m_fieldUnit(siFieldUnits)
                , tiltwaveFieldB(
                      T_Settings::BEAM_CENTER_Y_SI,
                      T_Settings::LASER_WAVELENGTH_SI,
                      T_Settings::ENVELOPE_DURATION_SI,
                      T_Settings::WAIST_SI,
                      T_Settings::PHI,
                      T_Settings::GROUP_VELOCITY_RATIO,
                      T_Settings::ARRIVAL_DELAY,
                      T_Settings::AUTO_ARRIVAL_DELAY,
                      T_Settings::FOCAL_PLANE_Z_SI,
                      T_Settings::PolarizationKind)
            {
            }

            HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
            {
                vec3_64 const invFieldUnit
                    = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);
                vec3_X const fieldAmplitude = precisionConvert<scalar_X>(T_Settings::PEAK_E_FIELD_SI * invFieldUnit);
                return window::smoothWindow(
                           m_currentStep,
                           T_Settings::windowBegin,
                           T_Settings::windowLimit,
                           T_Settings::windowSpan)
                       * fieldAmplitude * tiltwaveFieldB(gridPositionCells, m_currentStep);
            }

#if PARAM_PER_COMPONENT
            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE scalar_X fieldComponentAt(vecD_X const& gridPositionCells) const
            {
                scalar_64 const invFieldUnit = 1.0 / m_fieldUnit[T_componentIdx];
                scalar_X const fieldAmplitude = precisionConvert<scalar_X>(T_Settings::PEAK_E_FIELD_SI * invFieldUnit);
                return window::smoothWindow(
                           m_currentStep,
                           T_Settings::windowBegin,
                           T_Settings::windowLimit,
                           T_Settings::windowSpan)
                       * fieldAmplitude * tiltwaveFieldB.fieldComponentAt<T_componentIdx>(gridPositionCells, m_currentStep);
            }
#endif
        };
    }
}
