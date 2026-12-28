
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/ChargeConserving_iface.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/TrajectoryShapePair.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/cellStatus.hpp"
#include "plasmasim/fields/depositionScheme/AxisReorderedFieldAccess.hpp"
#include "plasmasim/fields/depositionScheme/segmentSplitPoint.hpp"

#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        //! shape pair of a segment along one axis, the start and end shapes knowing whether the segment starts
        //! or ends in the assignment cell of that axis
        template<typename T_AxisShape, typename T_Segment>
        DEVICE_INLINE auto assignedTrajectoryShape(T_Segment const& line, int const axisStatus, uint32_t const axis)
        {
            return makeTrajectoryShapePair(
                T_AxisShape{line.m_startPt[axis], cellstatus::test(axisStatus, cellstatus::Status::STARTS_IN_ASSIGN_CELL)},
                T_AxisShape{line.m_endPt[axis], cellstatus::test(axisStatus, cellstatus::Status::ENDS_IN_ASSIGN_CELL)});
        }

        //! finds the cell the segment is assigned to on each axis, flags where the segment starts and ends
        //! relative to it, and makes the segment relative to that cell; returns the cell
        template<bool T_hasEvenSupport, uint32_t T_numAxes, typename T_Item>
        DEVICE_INLINE NdVector<T_numAxes> moveToAssignmentCell(Line<T_Item>& line, NdVector<T_numAxes>& status)
        {
            NdVector<T_numAxes> cellOffset;

            for(uint32_t d = 0; d < spatialDims; ++d)
            {
                int startCellIdx;
                int endCellIdx;
                segmentSplitPoint<T_hasEvenSupport>(line.m_startPt[d], line.m_endPt[d], startCellIdx, endCellIdx);
                cellOffset[d] = startCellIdx < endCellIdx ? startCellIdx : endCellIdx;
                cellstatus::set(status[d], cellstatus::Status::STARTS_IN_ASSIGN_CELL, cellOffset[d] == startCellIdx);
                cellstatus::set(status[d], cellstatus::Status::ENDS_IN_ASSIGN_CELL, cellOffset[d] == endCellIdx);
                cellstatus::set(status[d], cellstatus::Status::EXITS_CELL, startCellIdx != endCellIdx);
            }

            for(uint32_t d = 0; d < spatialDims; ++d)
            {
                line.m_startPt[d] -= cellOffset[d];
                line.m_endPt[d] -= cellOffset[d];
            }
            return cellOffset;
        }

        template<typename T_FormFactor, typename T_DepositPolicy>
        struct ChargeConserving<T_FormFactor, T_DepositPolicy, AXES3>
        {
            using ChargeSpreadShape = typename T_FormFactor::ChargeDepositShape;
            static constexpr int supp = ChargeSpreadShape::support;

            static constexpr int currentLowerSpan = supp / 2 + 1 - (supp + 1) % 2;
            static constexpr int currentUpperSpan = (supp + 1) / 2 + 1;
            using LowerHalo = acclib::math::CT::Int<currentLowerSpan, currentLowerSpan, currentLowerSpan>;
            using UpperHalo = acclib::math::CT::Int<currentUpperSpan, currentUpperSpan, currentUpperSpan>;

            ACCLIB_CASSERT_MSG(
                __Esirkepov_supercell_or_number_of_guard_supercells_is_too_small_for_stencil,
                sizeof(T_FormFactor)
                    && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                           >= currentLowerSpan
                    && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                           >= currentUpperSpan);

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
                vec3_X const displacementCells = vec3_X(
                    velocityFunctor.x() * timeStepSize / cellExtent.x(),
                    velocityFunctor.y() * timeStepSize / cellExtent.y(),
                    velocityFunctor.z() * timeStepSize / cellExtent.z());
                PositionVec const oldPos = pos - displacementCells;
                Line<vec3_X> line(oldPos, pos);

                NdVector<AXES3> status;
                NdVector<AXES3> const cellOffset = moveToAssignmentCell<supp % 2 == 0, AXES3>(line, status);
                auto currentDensityField = currentDataBox.shift(cellOffset);

                depositAlongAxes<1, 2, 0>(worker, status, line, cellExtent.x(), currentDensityField);
                depositAlongAxes<2, 0, 1>(worker, status, line, cellExtent.y(), currentDensityField);
                depositAlongAxes<0, 1, 2>(worker, status, line, cellExtent.z(), currentDensityField);
            }

            //! deposits the current component along axis axisForZ, with the status, segment and field seen in
            //! the axis order (axisForX, axisForY, axisForZ)
            template<int axisForX, int axisForY, int axisForZ, typename T_FieldView, typename T_Executor>
            DEVICE_INLINE void depositAlongAxes(
                T_Executor const& worker,
                NdVector<AXES3> const& status,
                Line<vec3_X> const& line,
                scalar_X const cellFaceWidth,
                T_FieldView& currentDensityField)
            {
                depositAxisCurrent(
                    worker,
                    NdVector<AXES3>(status[axisForX], status[axisForY], status[axisForZ]),
                    permuteAxes<axisForX, axisForY, axisForZ>(line),
                    cellFaceWidth,
                    makeAxisReorderedFieldAccess<acclib::math::CT::Int<axisForX, axisForY, axisForZ>>(currentDensityField));
            }

            template<typename T_FieldView, typename T_AxisSwizzle, typename T_Executor>
            DEVICE_INLINE void depositAxisCurrent(
                T_Executor const& worker,
                NdVector<AXES3> const& ptclStatus,
                Line<vec3_X> const& line,
                scalar_X const cellFaceWidth,
                AxisReorderedFieldAccess<T_FieldView, T_AxisSwizzle> permutedCurrentView)
            {
                if(line.m_startPt[2] == line.m_endPt[2])
                    return;

                constexpr int begin = ChargeSpreadShape::begin;
                constexpr int end = begin + supp;
                static_assert(ChargeSpreadShape::end == end);

                using Policy = T_DepositPolicy;
                auto shapeX = assignedTrajectoryShape<typename Policy::template OuterAxisShape<ChargeSpreadShape>>(
                    line, ptclStatus[0], 0);
                auto shapeY = assignedTrajectoryShape<typename Policy::template MiddleAxisShape<ChargeSpreadShape>>(
                    line, ptclStatus[1], 1);
                auto shapeZ = assignedTrajectoryShape<typename Policy::template InnerAxisShape<ChargeSpreadShape>>(
                    line, ptclStatus[2], 2);

                scalar_X const transverseChargeFlux
                    = this->charge * (1.0_X / scalar_X(sim.scaledUnits.getCellExtent().componentProduct() * sim.scaledUnits.getStepSize()))
                      * cellFaceWidth;

                // a segment that leaves its cell on an axis covers one more node on that axis
                int const iLimit = end + cellstatus::sampleField(ptclStatus[0], cellstatus::Status::EXITS_CELL);
                int const jLimit = end + cellstatus::sampleField(ptclStatus[1], cellstatus::Status::EXITS_CELL);
                int const kLimit = end + cellstatus::sampleField(ptclStatus[2], cellstatus::Status::EXITS_CELL) - 1;
                for(int j = begin; j < jLimit; ++j)
                {
                    scalar_X const s0j = shapeY.S0(j);
                    scalar_X const dsj = shapeY.S1(j) - s0j;

                    for(int i = begin; i < iLimit; ++i)
                    {
                        scalar_X const s0i = shapeX.S0(i);
                        scalar_X const dsi = shapeX.S1(i) - s0i;

                        scalar_X const columnWeight
                            = -transverseChargeFlux
                              * (s0i * s0j + 0.5_X * (dsi * s0j + s0i * dsj) + (1.0_X / 3.0_X) * dsj * dsi);

                        depositInnerColumn(worker, permutedCurrentView, shapeZ, i, j, kLimit, columnWeight);
                    }
                }
            }

            //! adds the running current of one (i, j) column along the inner axis, node by node
            template<typename T_CurrentView, typename T_ShapePair, typename T_Executor>
            DEVICE_INLINE static void depositInnerColumn(
                T_Executor const& worker,
                T_CurrentView& permutedCurrentView,
                T_ShapePair const& shapeZ,
                int const i,
                int const j,
                int const kLimit,
                scalar_X const columnWeight)
            {
                auto const atomicOp = typename T_DepositPolicy::BlockCombineOp{};
                auto runningCurrent = 0.0_X;
                for(int k = ChargeSpreadShape::begin; k < kLimit; ++k)
                {
                    scalar_X const W = shapeZ.DS(k) * columnWeight;
                    runningCurrent += W;
                    atomicOp(worker, permutedCurrentView.template get<2>(i, j, k), runningCurrent);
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

#include "plasmasim/fields/depositionScheme/ChargeConserving/ChargeConserving2D.hpp"
