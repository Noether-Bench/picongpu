

#pragma once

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

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            constexpr scalar_64 cycleLength_SI(20.0e-6);
            scalar_64 const cellY_SI = tileCellCoord.y() * sim.si.getCellExtent().y();

            scalar_X const phaseArg = precisionConvert<scalar_X>(cellY_SI / cycleLength_SI * 2.0 * PI);
            return vec3_X(0.0, math::sin(phaseArg) / m_fieldUnit[1], 0.0);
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

        HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
        {
            constexpr scalar_64 cycleLength_SI(20.0e-6);
            scalar_64 const cellY_SI = tileCellCoord.y() * sim.si.getCellExtent().y();

            scalar_X const phaseArg = precisionConvert<scalar_X>(cellY_SI / cycleLength_SI * 2.0 * PI);
            return vec3_X(0.0, math::cos(phaseArg) / m_fieldUnit[1], 0.0);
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
            constexpr scalar_64 cycleLength_SI(20.0e-6);
            scalar_64 const cellY_SI = tileCellCoord.y() * sim.si.getCellExtent().y() * 1.0e6;

            scalar_X const phaseArg = precisionConvert<scalar_X>(cellY_SI / cycleLength_SI * 2.0 * PI);
            return vec3_X(0.0, math::cos(phaseArg) / m_fieldUnit[1], 0.0);
        }
    };

}
