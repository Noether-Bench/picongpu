
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/differenceOps/DifferenceOp_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor_iface.hpp"

#include <acclib/math/Vector.hpp>
#include <acclib/meta/TypeAccessors.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace finiteDiff
        {
            template<uint32_t T_axisIdx>
            struct ForwardDifferenceFunctor
            {
                using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

                using UpperHalo = typename acclib::math::CT::make_UnitVector<spatialDims, T_axisIdx, int>::type;

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                {
                    using Index = acclib::NdVector<spatialDims>;
                    auto const highOffset = acclib::math::unitVectorAlong<Index, T_axisIdx>();
                    return (data(highOffset) - data(Index{})) / sim.scaledUnits.getCellExtent()[T_axisIdx];
                }
            };

            namespace traits
            {
                template<uint32_t T_axisIdx>
                struct DifferenceFunctor<Forward, T_axisIdx>
                    : acclib::meta::accessors::Identity<ForwardDifferenceFunctor<T_axisIdx>>
                {
                };

            }
        }
    }
}
