
#pragma once

#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/CorrectedDifference_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor.hpp"
#include "plasmasim/fields/differenceOps/ForwardDifference.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor_iface.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/meta/TypeAccessors.hpp>
#include <acclib/types.hpp>

#include <algorithm>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace ckc
            {
                template<uint32_t T_axisIdx>
                struct DifferenceFunctor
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

                    template<typename T_FieldView>
                    HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                    {
                        constexpr uint32_t axis0 = T_axisIdx;
                        constexpr uint32_t axis1 = (axis0 + 1) % 3;
                        constexpr uint32_t axis2 = (axis0 + 2) % 3;

                        constexpr scalar_64 step[3]
                            = {sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), sim.scaledUnits.getCellExtent().z()};
                        constexpr scalar_64 sizeSqArr[3] = {step[0] * step[0], step[1] * step[1], step[2] * step[2]};

                        constexpr scalar_64 delta = std::min(
                            {sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), sim.scaledUnits.getCellExtent().z()});

                        constexpr scalar_64 minCellSq = delta * delta;

                        constexpr scalar_64 r[3] = {minCellSq / sizeSqArr[0], minCellSq / sizeSqArr[1], minCellSq / sizeSqArr[2]};

                        constexpr scalar_64 ratioProd = r[0] * r[1] * r[2];
                        constexpr scalar_64 ratioPairSum = r[0] * r[1] + r[1] * r[2] + r[2] * r[0];

                        constexpr scalar_64 neighborScale = 0.125 * (1.0 - ratioProd / ratioPairSum);
                        constexpr scalar_X neighborWeight1 = static_cast<scalar_X>(r[axis1] * neighborScale);
                        constexpr scalar_X neighborWeight2 = static_cast<scalar_X>(r[axis2] * neighborScale);

                        constexpr scalar_X diagonalWeight = static_cast<scalar_X>(
                            r[axis1] * r[axis2] * (0.0625 - 0.125 * (r[axis1] * r[axis2] / ratioPairSum)));

                        constexpr scalar_X alpha
                            = static_cast<scalar_X>(1.0 - 2.0 * neighborWeight1 - 2.0 * neighborWeight2 - 4.0 * diagonalWeight);

                        using Index = acclib::NdVector<spatialDims>;
                        auto const unitStep1 = acclib::math::unitVectorAlong<Index, axis1>();
                        auto const unitStep2 = acclib::math::unitVectorAlong<Index, axis2>();

                        ForwardDifferenceOp forwardDifference
                            = finiteDiff::makeDifferenceFunctor<finiteDiff::Forward, T_axisIdx>();

                        return alpha * forwardDifference(data)
                               + neighborWeight1 * forwardDifference(data.shift(unitStep1))
                               + neighborWeight1 * forwardDifference(data.shift(-unitStep1))

                               + neighborWeight2 * forwardDifference(data.shift(unitStep2))
                               + neighborWeight2 * forwardDifference(data.shift(-unitStep2))

                               + diagonalWeight * forwardDifference(data.shift(unitStep1 + unitStep2))
                               + diagonalWeight * forwardDifference(data.shift(unitStep1 - unitStep2))
                               + diagonalWeight * forwardDifference(data.shift(-unitStep1 + unitStep2))
                               + diagonalWeight * forwardDifference(data.shift(-unitStep1 - unitStep2));
                    }
                };

            }
        }

        namespace finiteDiff
        {
            namespace traits
            {
                template<uint32_t T_axisIdx>
                struct DifferenceFunctor<emSchemes::ckc::FiniteStencil, T_axisIdx>
                    : acclib::meta::accessors::Identity<emSchemes::ckc::DifferenceFunctor<T_axisIdx>>
                {
                };

            }
        }
    }
}
