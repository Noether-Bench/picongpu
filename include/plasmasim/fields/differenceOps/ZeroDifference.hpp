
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
            struct ZeroDifferenceFunctor
            {
                using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

                using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                {
                    return T_FieldView::ValueType::create(0.0_X);
                }
            };

            namespace traits
            {
                template<uint32_t T_axisIdx>
                struct DifferenceFunctor<Zero, T_axisIdx>
                    : acclib::meta::accessors::Identity<ZeroDifferenceFunctor<T_axisIdx>>
                {
                };

            }
        }
    }
}
