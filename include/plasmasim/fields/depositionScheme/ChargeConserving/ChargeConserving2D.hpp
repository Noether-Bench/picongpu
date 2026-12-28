
#pragma once

#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/ChargeConserving.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/TrajectoryShapePair.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/cellStatus.hpp"

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_FormFactor, typename T_DepositPolicy>
        struct ChargeConserving<T_FormFactor, T_DepositPolicy, AXES2>
        {
            using ChargeSpreadShape = typename T_FormFactor::ChargeDepositShape;
            static constexpr int supp = ChargeSpreadShape::support;

            static constexpr int currentLowerSpan = supp / 2 + 1 - (supp + 1) % 2;
            static constexpr int currentUpperSpan = (supp + 1) / 2 + 1;
            using LowerHalo = typename acclib::math::CT::make_IntFilled<2U, currentLowerSpan>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<2U, currentUpperSpan>::type;

            ACCLIB_CASSERT_MSG(
                __Esirkepov2D_supercell_or_number_of_guard_supercells_is_too_small_for_stencil,
                acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                        >= currentLowerSpan

                    && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                           >= currentUpperSpan);

            static constexpr int begin = ChargeSpreadShape::begin;
            static constexpr int end = begin + supp;
            static_assert(ChargeSpreadShape::end == end);

            using XShape = typename T_DepositPolicy::template InnerAxisShape<ChargeSpreadShape>;
            using YShape = typename T_DepositPolicy::template MiddleAxisShape<ChargeSpreadShape>;

            scalar_X charge;

            template<typename CurrentBoxParam, typename PositionVec, typename VelocityVec, typename CouplingType, typename T_Executor>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                CurrentBoxParam currentDataBox,
                PositionVec const pos,
                VelocityVec const velocityFunctor,
                CouplingType const charge,
                scalar_X const timeStepSize)
            {
                this->charge = charge;
                auto const cellExtent = sim.scaledUnits.getCellExtent();
                vec2_X const displacementCells = vec2_X(
                    velocityFunctor.x() * timeStepSize / cellExtent.x(),
                    velocityFunctor.y() * timeStepSize / cellExtent.y());
                PositionVec const oldPos = pos - displacementCells;
                Line<vec2_X> line(oldPos, pos);

                NdVector<AXES2> status;
                NdVector<AXES2> const cellOffset = moveToAssignmentCell<supp % 2 == 0, AXES2>(line, status);
                auto currentDensityField = currentDataBox.shift(cellOffset);

                depositAxisCurrent(
                    worker,
                    status,
                    line,
                    cellExtent.x(),
                    makeAxisReorderedFieldAccess<acclib::math::CT::Int<0, 1>>(currentDensityField));
                depositAxisCurrent(
                    worker,
                    NdVector<AXES2>(status[1], status[0]),
                    permuteAxes<1, 0>(line),
                    cellExtent.y(),
                    makeAxisReorderedFieldAccess<acclib::math::CT::Int<1, 0>>(currentDensityField));
                depositZComponent2D(worker, status, line, velocityFunctor.z(), currentDensityField);
            }

            template<typename T_FieldView, typename T_AxisSwizzle, typename T_Executor>
            DEVICE_INLINE void depositAxisCurrent(
                T_Executor const& worker,
                NdVector<spatialDims> const& ptclStatus,
                Line<vec2_X> const& line,
                scalar_X const cellFaceWidth,
                AxisReorderedFieldAccess<T_FieldView, T_AxisSwizzle> permutedCurrentView)
            {
                if(line.m_startPt[0] == line.m_endPt[0])
                    return;

                auto shapeX = assignedTrajectoryShape<XShape>(line, ptclStatus[0], 0);
                auto shapeY = assignedTrajectoryShape<YShape>(line, ptclStatus[1], 1);

                scalar_X const transverseChargeFlux
                    = this->charge * (1.0_X / scalar_X(sim.scaledUnits.getCellExtent().componentProduct() * sim.scaledUnits.getStepSize()))
                      * cellFaceWidth;

                int const yLimit = end + cellstatus::sampleField(ptclStatus[1], cellstatus::Status::EXITS_CELL);
                int const xLimit = end + cellstatus::sampleField(ptclStatus[0], cellstatus::Status::EXITS_CELL) - 1;
                auto const depositRow = [&](int const j, scalar_X const rowWeight)
                {
                    auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};
                    auto runningCurrent = 0.0_X;
                    for(int i = begin; i < xLimit; ++i)
                    {
                        scalar_X const W = shapeX.DS(i) * rowWeight;
                        runningCurrent += W;
                        atomicOp(worker, permutedCurrentView.template get<0>(i, j), runningCurrent);
                    }
                };

                for(int j = begin; j < yLimit; ++j)
                {
                    scalar_X const s0j = shapeY.S0(j);
                    scalar_X const dsj = shapeY.S1(j) - s0j;

                    depositRow(j, -transverseChargeFlux * (s0j + 0.5_X * dsj));
                }
            }

            template<typename T_CurrentField, typename T_Executor>
            DEVICE_INLINE void depositZComponent2D(
                T_Executor const& worker,
                NdVector<spatialDims> const& ptclStatus,
                Line<vec2_X> const& line,
                scalar_X const v_z,
                T_CurrentField permutedCurrentView)
            {
                if(v_z == 0.0_X)
                    return;

                auto shapeX = assignedTrajectoryShape<XShape>(line, ptclStatus[0], 0);
                auto shapeY = assignedTrajectoryShape<YShape>(line, ptclStatus[1], 1);

                scalar_X const zChargeFlux
                    = this->charge * (1.0_X / scalar_X(sim.scaledUnits.getCellExtent().componentProduct())) * v_z;
                int const exitFlagY = cellstatus::sampleField(ptclStatus[1], cellstatus::Status::EXITS_CELL);
                int const exitFlagX = cellstatus::sampleField(ptclStatus[0], cellstatus::Status::EXITS_CELL);
                auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};

                for(int i = begin; i < end + exitFlagX; ++i)
                {
                    scalar_X const s0i = shapeX.S0(i);
                    scalar_X const dsi = shapeX.S1(i) - s0i;

                    for(int j = begin; j < end + exitFlagY; ++j)
                    {
                        scalar_X const s0j = shapeY.S0(j);
                        scalar_X const dsj = shapeY.S1(j) - s0j;
                        scalar_X const W
                            = s0i * s0j + 0.5_X * (dsi * s0j + s0i * dsj) + (1.0_X / 3.0_X) * dsi * dsj;

                        scalar_X const j_z = W * zChargeFlux;
                        atomicOp(worker, permutedCurrentView(NdVector<AXES2>(i, j)).z(), j_z);
                    }
                }
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "ChargeConserving");
                return propertyList;
            }
        };

    }

}
