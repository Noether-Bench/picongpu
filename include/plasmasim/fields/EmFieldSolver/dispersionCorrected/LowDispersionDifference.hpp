
#pragma once

#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/LowDispersionDifference_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor.hpp"
#include "plasmasim/fields/differenceOps/ForwardDifference.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor_iface.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/meta/TypeAccessors.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace spurFree
            {
                namespace detail
                {
                    template<typename T_Sum, typename T_Difference, typename T_FieldView, typename T_Shift>
                    HOST_DEVICE_INLINE T_Sum addSymmetricNeighbors(
                        T_Sum const& sum,
                        T_Difference const& difference,
                        T_FieldView const& data,
                        T_Shift const& offset,
                        scalar_X const weight)
                    {
                        return sum + weight * difference(data.shift(offset)) + weight * difference(data.shift(-offset));
                    }
                }

                template<uint32_t T_spurFreeDirection, uint32_t T_axisIdx>
                struct DifferenceFunctor;

                template<uint32_t T_axisIdx>
                struct DifferenceFunctor<T_axisIdx, T_axisIdx>
                {
                private:
                    using ForwardDifferenceOp
                        = finiteDiff::DifferenceFunctor<finiteDiff::Forward, T_axisIdx>;

                public:
                    using LowerHalo = typename acclib::math::CT::add<
                        typename acclib::math::CT::make_IntFilled<spatialDims, 1>::type,
                        typename plasmasim::traits::LowerExtentOf<ForwardDifferenceOp>::type>::type;

                    using UpperHalo = typename acclib::math::CT::add<
                        typename acclib::math::CT::make_IntFilled<spatialDims, 1>::type,
                        typename plasmasim::traits::UpperExtentOf<ForwardDifferenceOp>::type>::type;

                    HOST_DEVICE_INLINE DifferenceFunctor() : delta(dispersionDelta())
                    {
                        constexpr uint32_t axis0 = T_axisIdx;

                        scalar_64 neighborWeights[2];
                        for(uint32_t side = 0u; side < 2u; ++side)
                        {
                            uint32_t const axis = (axis0 + 1u + side) % 3;
                            scalar_64 const cellRatio
                                = axis < spatialDims ? sim.scaledUnits.getCellExtent()[axis0] / sim.scaledUnits.getCellExtent()[axis] : 0.0;
                            neighborWeights[side] = 0.125 * cellRatio * cellRatio;
                        }
                        alpha = static_cast<scalar_X>(1.0 - 2.0 * neighborWeights[0] - 2.0 * neighborWeights[1] - 3.0 * delta);
                    }

                    template<typename T_FieldView>
                    HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                    {
                        constexpr uint32_t axis0 = T_axisIdx;
                        constexpr uint32_t axis1 = (axis0 + 1) % 3;
                        constexpr uint32_t axis2 = (axis0 + 2) % 3;

                        constexpr scalar_X cellRatio1 = axis1 < spatialDims ? cellStep(axis0) / cellStep(axis1) : 0.0_X;
                        constexpr scalar_X cellRatio2 = axis2 < spatialDims ? cellStep(axis0) / cellStep(axis2) : 0.0_X;
                        constexpr scalar_X neighborWeight1 = 0.125_X * cellRatio1 * cellRatio1;
                        constexpr scalar_X neighborWeight2 = 0.125_X * cellRatio2 * cellRatio2;

                        using Index = acclib::NdVector<spatialDims>;
                        ForwardDifferenceOp forwardDifference
                            = finiteDiff::makeDifferenceFunctor<finiteDiff::Forward, T_axisIdx>();

                        auto sum = alpha * forwardDifference(data);
                        sum = detail::addSymmetricNeighbors(
                            sum,
                            forwardDifference,
                            data,
                            acclib::math::unitVectorAlong<Index, axis1>(),
                            neighborWeight1);
                        sum = detail::addSymmetricNeighbors(
                            sum,
                            forwardDifference,
                            data,
                            acclib::math::unitVectorAlong<Index, axis2>(),
                            neighborWeight2);
                        return sum + longitudinalCorrection(data);
                    }

                private:
                    HOST_DEVICE_INLINE static scalar_X dispersionDelta()
                    {
                        constexpr uint32_t axis0 = T_axisIdx;

                        scalar_64 const courantInv
                            = sim.scaledUnits.getCellExtent()[axis0] / (sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getStepSize());
                        scalar_64 const boostCoefficient
                            = courantInv
                              * math::sin(
                                  acclib::math::Pi<scalar_64>::halfPi * scalar_64(sim.scaledUnits.getLightVelocity())
                                  * scalar_64(sim.scaledUnits.getStepSize()) / scalar_64(sim.scaledUnits.getCellExtent()[axis0]));
                        return static_cast<scalar_X>(0.25 * (1.0 - boostCoefficient * boostCoefficient));
                    }

                    HOST_DEVICE_INLINE static constexpr scalar_X cellStep(uint32_t const axis)
                    {
                        constexpr scalar_X step[3]
                            = {sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), sim.scaledUnits.getCellExtent().z()};
                        return step[axis];
                    }

                    template<typename T_FieldView>
                    HOST_DEVICE_INLINE auto longitudinalCorrection(T_FieldView const& data) const
                    {
                        using Index = acclib::NdVector<spatialDims>;
                        auto const doubleUnitStep0 = 2 * acclib::math::unitVectorAlong<Index, T_axisIdx>();
                        auto const negUnitStep0 = -acclib::math::unitVectorAlong<Index, T_axisIdx>();
                        return delta * (data(doubleUnitStep0) - data(negUnitStep0)) / cellStep(T_axisIdx);
                    }

                    scalar_X alpha;

                    scalar_X delta;
                };

                template<uint32_t T_spurFreeDirection, uint32_t T_axisIdx>
                struct DifferenceFunctor
                {
                    ACCLIB_CASSERT_MSG(
                        _spur_free_solver_axis_z_is_not_supported_for_2d,
                        T_spurFreeDirection < spatialDims);

                    ACCLIB_CASSERT_MSG(
                        _internal_error_wrong_spur_free_op_specialization,
                        T_spurFreeDirection != T_axisIdx);

                private:
                    using ForwardDifferenceOp
                        = finiteDiff::DifferenceFunctor<finiteDiff::Forward, T_axisIdx>;

                public:
                    using LowerHalo = typename acclib::math::CT::add<
                        typename acclib::math::CT::make_UnitVector<spatialDims, T_spurFreeDirection, int>::type,
                        typename plasmasim::traits::LowerExtentOf<ForwardDifferenceOp>::type>::type;

                    using UpperHalo = typename acclib::math::CT::add<
                        typename acclib::math::CT::make_UnitVector<spatialDims, T_spurFreeDirection, int>::type,
                        typename plasmasim::traits::UpperExtentOf<ForwardDifferenceOp>::type>::type;

                    template<typename T_FieldView>
                    HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                    {
                        constexpr scalar_X beta = 0.125_X;
                        constexpr scalar_X alpha = 1.0_X - 2.0_X * beta;
                        ForwardDifferenceOp forwardDifference
                            = finiteDiff::makeDifferenceFunctor<finiteDiff::Forward, T_axisIdx>();
                        auto const unitStepFree
                            = acclib::math::unitVectorAlong<acclib::NdVector<spatialDims>, T_spurFreeDirection>();
                        return detail::addSymmetricNeighbors(alpha * forwardDifference(data), forwardDifference, data, unitStepFree, beta);
                    }
                };

            }
        }

        namespace finiteDiff
        {
            namespace traits
            {
                template<uint32_t T_spurFreeDirection, uint32_t T_axisIdx>
                struct DifferenceFunctor<emSchemes::spurFree::FiniteStencil<T_spurFreeDirection>, T_axisIdx>
                    : acclib::meta::accessors::Identity<
                          emSchemes::spurFree::DifferenceFunctor<T_spurFreeDirection, T_axisIdx>>
                {
                };

            }
        }
    }
}
