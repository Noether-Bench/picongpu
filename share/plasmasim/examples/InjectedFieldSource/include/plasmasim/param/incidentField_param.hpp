

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            class FunctorStepBase
            {
            public:
                static constexpr scalar_64 CARRIER_PERIOD_SI = 0.0211e-9;
                static constexpr scalar_64 LASER_WAVELENGTH_SI = CARRIER_PERIOD_SI * sim.si.getLightVelocity();
                static constexpr scalar_64 UNITCONV_A0_to_PeakField_SI
                    = -2.0 * PI / LASER_WAVELENGTH_SI * sim.si.getLeptonMass() * sim.si.getLightVelocity()
                      * sim.si.getLightVelocity() / sim.si.getElementaryCharge();
                static constexpr scalar_64 A0 = 8.0;
                static constexpr scalar_64 PEAK_E_FIELD_SI = A0 * UNITCONV_A0_to_PeakField_SI;
                static constexpr scalar_64 ENVELOPE_TIME_SI = 0.026e-9;

                static constexpr scalar_64 PULSE_MIDPOINT_X_SI = 80.0e-3;
                static constexpr scalar_64 PULSE_WIDTH_X_SI = 8.0e-3;
                static constexpr scalar_64 PULSE_MIDPOINT_Y_SI = 40.0e-3;
                static constexpr scalar_64 PULSE_WIDTH_Y_SI = 8.0e-3;
                static constexpr scalar_64 PULSE_MIDPOINT_Z_SI = 64.0e-3;
                static constexpr scalar_64 PULSE_WIDTH_Z_SI = 10.0e-3;

                static constexpr uint32_t ENVELOPE_TIME_STEPS = ENVELOPE_TIME_SI / sim.si.getStepSize();
                static constexpr uint32_t PULSE_MIDPOINT_X_CELLS = PULSE_MIDPOINT_X_SI / sim.si.getCellExtent().x();
                static constexpr uint32_t PULSE_WIDTH_X_CELLS = PULSE_WIDTH_X_SI / sim.si.getCellExtent().x();
                static constexpr uint32_t PULSE_MIDPOINT_Y_CELLS = PULSE_MIDPOINT_Y_SI / sim.si.getCellExtent().y();
                static constexpr uint32_t PULSE_WIDTH_Y_CELLS = PULSE_WIDTH_Y_SI / sim.si.getCellExtent().y();
                static constexpr uint32_t PULSE_MIDPOINT_Z_CELLS = PULSE_MIDPOINT_Z_SI / sim.si.getCellExtent().z();
                static constexpr uint32_t PULSE_WIDTH_Z_CELLS = PULSE_WIDTH_Z_SI / sim.si.getCellExtent().z();

                static constexpr scalar_64 initializationEnvelopeTimeSI = 16.0 * ENVELOPE_TIME_SI;

                HOST_INLINE FunctorStepBase(scalar_X const currentStep)
                {
                    auto const scaledTimeOffset
                        = (currentStep * sim.si.getStepSize() - 0.5 * initializationEnvelopeTimeSI) / ENVELOPE_TIME_SI;
                    temporalWeight = static_cast<scalar_X>(math::exp(-scaledTimeOffset * scaledTimeOffset));
                    instant = currentStep * sim.si.getStepSize();
                }

                HOST_DEVICE_INLINE scalar_X computeXMinEdgeValueSI(vecD_X const& gridPositionCells) const
                {
                    auto const k = 2.0_X * M_PI / LASER_WAVELENGTH_SI;
                    auto const x = gridPositionCells.x() * sim.si.getCellExtent().x();
                    auto const propagationProfile = temporalWeight * sin(k * (x - sim.si.getLightVelocity() * instant));
                    auto const scaledOffsetY = (gridPositionCells.y() - PULSE_MIDPOINT_Y_CELLS) / PULSE_WIDTH_Y_CELLS;
                    auto scaledOffsetZ = 0.0;
                    if constexpr(spatialDims == 3)
                        scaledOffsetZ = (gridPositionCells[2] - PULSE_MIDPOINT_Z_CELLS) / PULSE_WIDTH_Z_CELLS;
                    auto const transverseProfile = math::exp(-(scaledOffsetY * scaledOffsetY + scaledOffsetZ * scaledOffsetZ));
                    return PEAK_E_FIELD_SI * propagationProfile * transverseProfile;
                }

                HOST_DEVICE_INLINE scalar_X computeYMaxEdgeValueSI(vecD_X const& gridPositionCells) const
                {
                    auto const k = 2.0_X * M_PI / LASER_WAVELENGTH_SI;
                    auto const y = gridPositionCells.y() * sim.si.getCellExtent().y();
                    auto const propagationProfile = temporalWeight * sin(k * (y + sim.si.getLightVelocity() * instant));
                    auto const scaledOffsetX = (gridPositionCells.x() - PULSE_MIDPOINT_Y_CELLS) / PULSE_WIDTH_X_CELLS;
                    auto scaledOffsetZ = 0.0;
                    if constexpr(spatialDims == 3)
                        scaledOffsetZ = (gridPositionCells[2] - PULSE_MIDPOINT_Z_CELLS) / PULSE_WIDTH_Z_CELLS;
                    auto const transverseProfile = math::exp(-(scaledOffsetX * scaledOffsetX + scaledOffsetZ * scaledOffsetZ));
                    return PEAK_E_FIELD_SI * propagationProfile * transverseProfile;
                }

            private:
                scalar_X temporalWeight;

                scalar_X instant;
            };

            class FunctorXMinInjectedE : public FunctorStepBase
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_INLINE FunctorXMinInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : FunctorStepBase(currentStep)
                    , m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const edgeValueSI = computeXMinEdgeValueSI(gridPositionCells);
                    auto const fieldValueSI = vec3_X(0.0_X, edgeValueSI, 0.0_X);
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            class FunctorXMinInjectedB : public FunctorStepBase
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_INLINE FunctorXMinInjectedB(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : FunctorStepBase(currentStep)
                    , m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const edgeValueSI = computeXMinEdgeValueSI(gridPositionCells);
                    auto const fieldValueSI = vec3_X(0.0_X, 0.0_X, edgeValueSI) / sim.si.getLightVelocity();
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            template<int32_t T_lagSteps>
            class FunctorYMaxInjectedE : public FunctorStepBase
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_INLINE FunctorYMaxInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : FunctorStepBase(currentStep - static_cast<scalar_X>(T_lagSteps))
                    , m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const edgeValueSI = computeYMaxEdgeValueSI(gridPositionCells);
                    auto const fieldValueSI = vec3_X(edgeValueSI, 0.0_X, 0.0_X);
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            template<int32_t T_lagSteps>
            class FunctorYMaxInjectedB : public FunctorStepBase
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_INLINE FunctorYMaxInjectedB(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : FunctorStepBase(currentStep - static_cast<scalar_X>(T_lagSteps))
                    , m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const edgeValueSI = computeYMaxEdgeValueSI(gridPositionCells);
                    auto const fieldValueSI = vec3_X(0.0_X, 0.0_X, edgeValueSI) / sim.si.getLightVelocity();
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            using XMinFieldProfile = profiles::Free<FunctorXMinInjectedE, FunctorXMinInjectedB>;

            using YMaxFieldProfile = profiles::Free<FunctorYMaxInjectedE<0>, FunctorYMaxInjectedB<0>>;

            using YMaxDelayedFieldProfile = profiles::Free<FunctorYMaxInjectedE<100>, FunctorYMaxInjectedB<100>>;

            using XLow = XMinFieldProfile;
            using XHigh = profiles::None;
            using YLow = profiles::None;
            using YHigh = MakeList_t<YMaxFieldProfile, YMaxDelayedFieldProfile>;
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
