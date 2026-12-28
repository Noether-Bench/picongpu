#pragma once

#include "plasmasim/fields/background/templates/TILTWAVE/TILTWAVE.hpp"

namespace plasmasim
{
    class ExternalFieldE
    {
    public:
        static constexpr bool AffectsParticlePush = true;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        const templates::twts::TiltWaveElectricField tiltwaveFieldE;

        HOST_INLINE ExternalFieldE(vec3_64 const siFieldUnits)
            : m_fieldUnit(siFieldUnits)
            , tiltwaveFieldE(3.0e-6, 0.8e-6, 2.5e-15, 1.2e-6, 3.0e-6, 60. * (PI / 180.), 1.0, 8.0e-15, false)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldE(ExternalFieldE const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            vec3_64 const invFieldUnit = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);
            return precisionConvert<scalar_X>(1.0e12 * invFieldUnit) * tiltwaveFieldE(tileCellCoord, currentStep);
        }
    };

    class ExternalFieldB
    {
    public:
        static constexpr bool AffectsParticlePush = true;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        const templates::twts::TiltWaveMagneticField tiltwaveFieldB;

        HOST_INLINE ExternalFieldB(vec3_64 const siFieldUnits)
            : m_fieldUnit(siFieldUnits)
            , tiltwaveFieldB(3.0e-6, 0.8e-6, 2.5e-15, 1.2e-6, 3.0e-6, 60. * (PI / 180.), 1.0, 8.0e-15, false)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldB(ExternalFieldB const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            vec3_64 const invFieldUnit = vec3_64(1.0 / m_fieldUnit[0], 1.0 / m_fieldUnit[1], 1.0 / m_fieldUnit[2]);
            return precisionConvert<scalar_X>(3.3e3 * invFieldUnit) * tiltwaveFieldB(tileCellCoord, currentStep);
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
