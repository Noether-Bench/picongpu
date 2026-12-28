
#pragma once

#include "plasmasim/fields/depositionScheme/EmZ/EmZ_iface.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/TrajectoryShapePair.hpp"
#include "plasmasim/fields/depositionScheme/AxisReorderedFieldAccess.hpp"

namespace plasmasim
{
    namespace currentDeposit
    {
        namespace emz
        {
            //! charge per time step through a cell face, the face lying across an axis of the given cell width
            DEVICE_INLINE scalar_X faceChargeFlux(scalar_X const cellWidth, scalar_X const chargePerCellVolume)
            {
                return cellWidth * chargePerCellVolume / sim.scaledUnits.getStepSize();
            }

            //! shape pair of a segment along one axis; the segment lies within one cell, so both ends are
            //! assigned to it
            template<typename T_AxisShape, typename T_Segment>
            DEVICE_INLINE auto trajectoryShape(T_Segment const& line, uint32_t const axis)
            {
                return makeTrajectoryShapePair(
                    T_AxisShape{line.m_startPt[axis], true},
                    T_AxisShape{line.m_endPt[axis], true});
            }

            template<typename T_DepositPolicy, typename T_ChargeSpreadShape, int T_firstOffset, int T_lastOffset>
            struct LineCurrentDeposit<T_DepositPolicy, T_ChargeSpreadShape, T_firstOffset, T_lastOffset, AXES3>
            {
                using OuterShape = typename T_DepositPolicy::template OuterAxisShape<T_ChargeSpreadShape>;
                using MiddleShape = typename T_DepositPolicy::template MiddleAxisShape<T_ChargeSpreadShape>;
                using InnerShape = typename T_DepositPolicy::template InnerAxisShape<T_ChargeSpreadShape>;

                template<typename T_FieldView, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_FieldView currentDensityField,
                    Line<vec3_X> const& line,
                    scalar_X const chargePerCellVolume) const
                {
                    auto const cellExtent = sim.scaledUnits.getCellExtent();
                    depositAxisCurrent(
                        worker,
                        permuteAxes<1, 2, 0>(line),
                        faceChargeFlux(cellExtent.x(), chargePerCellVolume),
                        makeAxisReorderedFieldAccess<acclib::math::CT::Int<1, 2, 0>>(currentDensityField));
                    depositAxisCurrent(
                        worker,
                        permuteAxes<2, 0, 1>(line),
                        faceChargeFlux(cellExtent.y(), chargePerCellVolume),
                        makeAxisReorderedFieldAccess<acclib::math::CT::Int<2, 0, 1>>(currentDensityField));
                    depositAxisCurrent(
                        worker,
                        line,
                        faceChargeFlux(cellExtent.z(), chargePerCellVolume),
                        makeAxisReorderedFieldAccess<acclib::math::CT::Int<0, 1, 2>>(currentDensityField));
                }

                template<typename T_FieldView, typename T_AxisSwizzle, typename T_Segment, typename T_Executor>
                DEVICE_INLINE void depositAxisCurrent(
                    T_Executor const& worker,
                    T_Segment const& line,
                    scalar_X const transverseChargeFlux,
                    AxisReorderedFieldAccess<T_FieldView, T_AxisSwizzle> permutedCurrentView) const
                {
                    if(line.m_startPt[2] == line.m_endPt[2])
                        return;

                    auto const shapeX = trajectoryShape<OuterShape>(line, 0);
                    auto const shapeY = trajectoryShape<MiddleShape>(line, 1);
                    auto const shapeZ = trajectoryShape<InnerShape>(line, 2);

                    auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};

                    for(int i = T_firstOffset; i < T_lastOffset; ++i)
                    {
                        scalar_X const s0i = shapeX.S0(i);
                        scalar_X const dsi = shapeX.S1(i) - s0i;
                        for(int j = T_firstOffset; j < T_lastOffset; ++j)
                        {
                            scalar_X const s0j = shapeY.S0(j);
                            scalar_X const dsj = shapeY.S1(j) - s0j;

                            scalar_X tmp
                                = -transverseChargeFlux
                                  * (s0i * s0j + 0.5_X * (dsi * s0j + s0i * dsj) + (1.0_X / 3.0_X) * dsj * dsi);
                            auto runningCurrent = 0.0_X;
                            for(int k = T_firstOffset; k < T_lastOffset - 1; ++k)
                            {
                                scalar_X const W = shapeZ.DS(k) * tmp;
                                runningCurrent += W;
                                atomicOp(worker, permutedCurrentView.template get<2>(i, j, k), runningCurrent);
                            }
                        }
                    }
                }
            };

            template<typename T_DepositPolicy, typename T_ChargeSpreadShape, int T_firstOffset, int T_lastOffset>
            struct LineCurrentDeposit<T_DepositPolicy, T_ChargeSpreadShape, T_firstOffset, T_lastOffset, AXES2>
            {
                using InnerShape = typename T_DepositPolicy::template InnerAxisShape<T_ChargeSpreadShape>;
                using MiddleShape = typename T_DepositPolicy::template MiddleAxisShape<T_ChargeSpreadShape>;

                template<typename T_FieldView, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_FieldView currentDensityField,
                    Line<vec2_X> const& line,
                    scalar_X const chargePerCellVolume) const
                {
                    auto const cellExtent = sim.scaledUnits.getCellExtent();
                    depositAxisCurrent(
                        worker,
                        line,
                        faceChargeFlux(cellExtent.x(), chargePerCellVolume),
                        makeAxisReorderedFieldAccess<acclib::math::CT::Int<0, 1>>(currentDensityField));
                    depositAxisCurrent(
                        worker,
                        permuteAxes<1, 0>(line),
                        faceChargeFlux(cellExtent.y(), chargePerCellVolume),
                        makeAxisReorderedFieldAccess<acclib::math::CT::Int<1, 0>>(currentDensityField));
                }

                template<typename T_FieldView, typename T_AxisSwizzle, typename T_Segment, typename T_Executor>
                DEVICE_INLINE void depositAxisCurrent(
                    T_Executor const& worker,
                    T_Segment const& line,
                    scalar_X const transverseChargeFlux,
                    AxisReorderedFieldAccess<T_FieldView, T_AxisSwizzle> permutedCurrentView) const
                {
                    if(line.m_startPt[0] == line.m_endPt[0])
                        return;

                    auto const shapeX = trajectoryShape<InnerShape>(line, 0);
                    auto const shapeY = trajectoryShape<MiddleShape>(line, 1);

                    auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};

                    for(int j = T_firstOffset; j < T_lastOffset; ++j)
                    {
                        scalar_X const s0j = shapeY.S0(j);
                        scalar_X const dsj = shapeY.S1(j) - s0j;

                        scalar_X const rowWeight = -transverseChargeFlux * (s0j + 0.5_X * dsj);
                        auto runningCurrent = 0.0_X;
                        for(int i = T_firstOffset; i < T_lastOffset - 1; ++i)
                        {
                            scalar_X const W = shapeX.DS(i) * rowWeight;
                            runningCurrent += W;
                            atomicOp(worker, permutedCurrentView.template get<0>(i, j), runningCurrent);
                        }
                    }
                }

                template<typename T_CurrentField, typename T_Segment, typename T_Executor>
                DEVICE_INLINE void depositZComponent(
                    T_Executor const& worker,
                    T_Segment const& line,
                    scalar_X const zChargeFlux,
                    T_CurrentField permutedCurrentView) const
                {
                    if(zChargeFlux == 0.0_X)
                        return;

                    auto const shapeX = trajectoryShape<InnerShape>(line, 0);
                    auto const shapeY = trajectoryShape<MiddleShape>(line, 1);

                    //! start weight and its change over the step along the middle axis, per cell offset
                    constexpr int width = T_lastOffset - T_firstOffset;
                    scalar_X startWeightY[width];
                    scalar_X weightChangeY[width];
                    for(int j = T_firstOffset; j < T_lastOffset; ++j)
                    {
                        startWeightY[j - T_firstOffset] = shapeY.S0(j);
                        weightChangeY[j - T_firstOffset] = shapeY.S1(j) - startWeightY[j - T_firstOffset];
                    }

                    auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};
                    for(int i = T_firstOffset; i < T_lastOffset; ++i)
                    {
                        scalar_X const s0i = shapeX.S0(i);
                        scalar_X const dsi = shapeX.S1(i) - s0i;
                        for(int j = T_firstOffset; j < T_lastOffset; ++j)
                        {
                            scalar_X const s0j = startWeightY[j - T_firstOffset];
                            scalar_X const dsj = weightChangeY[j - T_firstOffset];
                            scalar_X W = s0i * s0j + 0.5_X * (dsi * s0j + s0i * dsj) + (1.0_X / 3.0_X) * dsi * dsj;

                            scalar_X const j_z = W * zChargeFlux;
                            atomicOp(worker, permutedCurrentView(NdVector<AXES2>(i, j)).z(), j_z);
                        }
                    }
                }
            };

        } // namespace emz
    } // namespace currentDeposit
} // namespace plasmasim
