
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dimensions/NdVector.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace currentFilter
        {
            struct None
            {
                static constexpr uint32_t dim = spatialDims;

                using LowerHalo = typename acclib::math::CT::make_IntFilled<dim, 0>::type;
                using UpperHalo = LowerHalo;

                template<typename T_ElectricFieldView, typename T_MagneticFieldView, typename T_CurrentFieldView>
                HOST_DEVICE_INLINE void operator()(
                    T_ElectricFieldView electricField,
                    T_MagneticFieldView const,
                    T_CurrentFieldView const currentDensityField,
                    scalar_X const boostCoefficient)
                {
                    NdVector<dim> const self;
                    electricField(self) += boostCoefficient * currentDensityField(self);
                }

                static acclib::traits::PropertyTree describeProperties()
                {
                    acclib::traits::PropertyTree propertyList("name", "none");
                    return propertyList;
                }
            };

        }
    }

    namespace traits
    {
        template<>
        struct HaloOf<fields::currentFilter::None>
        {
        private:
            using InterpolationType = fields::currentFilter::None;

        public:
            using LowerHalo = typename InterpolationType::LowerHalo;
            using UpperHalo = typename InterpolationType::UpperHalo;
        };

    }
}
