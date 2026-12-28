
#pragma once

namespace plasmasim
{
    class ExternalFieldE
    {
    public:
        static constexpr bool AffectsParticlePush = true;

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
            return vec3_X(0.0, 0.0, -10.0e6 / m_fieldUnit[2]);
        }
    };

    class ExternalFieldB
    {
    public:
        static constexpr bool AffectsParticlePush = true;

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
            return vec3_X(0.0, 0.0, 50.0 / m_fieldUnit[2]);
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

        HOST_DEVICE_INLINE vec3_X operator()(
            NdVector<spatialDims> const&  ,
            uint32_t const
        ) const
        {
            return vec3_X(0.0, 0.0, 0.0);
        }
    };

}
