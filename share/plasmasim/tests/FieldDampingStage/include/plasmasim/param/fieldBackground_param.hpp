

#pragma once

#ifndef PARAM_CELLS_PER_AXIS
#    define PARAM_CELLS_PER_AXIS 60
#endif

namespace plasmasim
{
    class ExternalFieldE
    {
    public:
        static constexpr bool AffectsParticlePush = false;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        HOST_INLINE ExternalFieldE(vec3_64 const siFieldUnits) : m_fieldUnit(siFieldUnits)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldE(ExternalFieldE const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(
            NdVector<spatialDims> const&  ,
            uint32_t const
        ) const
        {
            return vec3_X(0.0, 0.0, 0.0);
        }
    };

    class ExternalFieldB
    {
    public:
        static constexpr bool AffectsParticlePush = false;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        HOST_INLINE ExternalFieldB(vec3_64 const siFieldUnits) : m_fieldUnit(siFieldUnits)
        {
        }

        HOST_DEVICE_INLINE ExternalFieldB(ExternalFieldB const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(
            NdVector<spatialDims> const&  ,
            uint32_t const
        ) const
        {
            return vec3_X(0.0, 0.0, 0.0);
        }
    };

    class ExternalCurrentJ
    {
    public:
        static constexpr bool activated = true;


        static constexpr int32_t patchCenterX = int32_t(.5_X * PARAM_CELLS_PER_AXIS);
        static constexpr int32_t patchCenterY = int32_t(.5_X * PARAM_CELLS_PER_AXIS);
        static constexpr scalar_X patchHalfSize = 1._X;

        scalar_X peakCurrentSI = -2._X;

        ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

        HOST_INLINE ExternalCurrentJ(vec3_64 const siFieldUnits) : m_fieldUnit(siFieldUnits)
        {
        }

        HOST_DEVICE_INLINE ExternalCurrentJ(ExternalCurrentJ const&) = default;

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            scalar_X injectedCurrent = 0.0_X;

            if(math::abs(scalar_X(static_cast<int32_t>(tileCellCoord.x()) - patchCenterX) + .5_X) < patchHalfSize
               && math::abs(scalar_X(static_cast<int32_t>(tileCellCoord.y()) - patchCenterY) + .5_X) < patchHalfSize)
            {
                scalar_X const duration = 26.53e-12 / sim.si.getStepSize();
                scalar_X const delay = 4._X * duration;
                scalar_X const scaledPulseTime = (static_cast<scalar_X>(currentStep) - delay) / duration;
                injectedCurrent = peakCurrentSI * scaledPulseTime * math::exp(-scaledPulseTime * scaledPulseTime);
            }

            return vec3_X(
                0.0_X,
                injectedCurrent / m_fieldUnit[1],
                0.0_X);
        }
    };

}
