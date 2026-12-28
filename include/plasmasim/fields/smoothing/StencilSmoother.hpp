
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
            namespace detail
            {
                template<uint32_t T_spaceDim>
                struct StencilSmoother;

                template<>
                struct StencilSmoother<AXES3>
                {
                    static constexpr uint32_t dim = AXES3;

                    using LowerHalo = typename acclib::math::CT::make_IntFilled<dim, 1>::type;
                    using UpperHalo = LowerHalo;

                    template<typename T_ElectricFieldView, typename T_MagneticFieldView, typename T_CurrentFieldView>
                    HOST_DEVICE_INLINE void operator()(
                        T_ElectricFieldView electricField,
                        T_MagneticFieldView const,
                        T_CurrentFieldView const currentDensityField,
                        scalar_X const boostCoefficient)
                    {
                        using CurrentType = typename T_CurrentFieldView::ValueType;
                        using DS = NdVector<dim>;

                        constexpr scalar_X M = 8.0;
                        constexpr scalar_X S = 4.0;
                        constexpr scalar_X D = 2.0;
                        constexpr scalar_X T = 1.0;

                        CurrentType smoothedCurrent =
                            T
                                * (currentDensityField(DS(-1, -1, -1)) + currentDensityField(DS(+1, -1, -1)) + currentDensityField(DS(-1, +1, -1))
                                   + currentDensityField(DS(+1, +1, -1)) + currentDensityField(DS(-1, -1, +1)) + currentDensityField(DS(+1, -1, +1))
                                   + currentDensityField(DS(-1, +1, +1)) + currentDensityField(DS(+1, +1, +1)))
                            +
                            D
                                * (currentDensityField(DS(-1, -1, 0)) + currentDensityField(DS(+1, -1, 0)) + currentDensityField(DS(-1, +1, 0))
                                   + currentDensityField(DS(+1, +1, 0)) + currentDensityField(DS(-1, 0, -1)) + currentDensityField(DS(+1, 0, -1))
                                   + currentDensityField(DS(-1, 0, +1)) + currentDensityField(DS(+1, 0, +1)) + currentDensityField(DS(0, -1, -1))
                                   + currentDensityField(DS(0, +1, -1)) + currentDensityField(DS(0, -1, +1)) + currentDensityField(DS(0, +1, +1)))
                            +
                            S
                                * (currentDensityField(DS(-1, 0, 0)) + currentDensityField(DS(+1, 0, 0)) + currentDensityField(DS(0, -1, 0))
                                   + currentDensityField(DS(0, +1, 0)) + currentDensityField(DS(0, 0, -1)) + currentDensityField(DS(0, 0, +1)))
                            +
                            M * (currentDensityField(DS(0, 0, 0)));

                        constexpr scalar_X invWeightSum = 1._X / (M + 6._X * S + 12._X * D + 8._X * T);
                        smoothedCurrent *= invWeightSum;
                        *electricField += boostCoefficient * smoothedCurrent;
                    }
                };

                template<>
                struct StencilSmoother<AXES2>
                {
                    static constexpr uint32_t dim = AXES2;

                    using LowerHalo = typename acclib::math::CT::make_IntFilled<dim, 1>::type;
                    using UpperHalo = LowerHalo;

                    template<typename T_ElectricFieldView, typename T_MagneticFieldView, typename T_CurrentFieldView>
                    HOST_DEVICE_INLINE void operator()(
                        T_ElectricFieldView electricField,
                        T_MagneticFieldView const,
                        T_CurrentFieldView const currentDensityField,
                        scalar_X const boostCoefficient)
                    {
                        using CurrentType = typename T_CurrentFieldView::ValueType;
                        using DS = NdVector<dim>;

                        constexpr scalar_X M = 4.0;
                        constexpr scalar_X S = 2.0;
                        constexpr scalar_X D = 1.0;

                        CurrentType smoothedCurrent =
                            D * (currentDensityField(DS(-1, -1)) + currentDensityField(DS(+1, -1)) + currentDensityField(DS(-1, +1)) + currentDensityField(DS(+1, +1))) +
                            S * (currentDensityField(DS(-1, 0)) + currentDensityField(DS(+1, 0)) + currentDensityField(DS(0, -1)) + currentDensityField(DS(0, +1))) +
                            M * (currentDensityField(DS(0, 0)));

                        constexpr scalar_X invWeightSum = 1._X / (M + 4._X * S + 4._X * D);
                        smoothedCurrent *= invWeightSum;
                        *electricField += boostCoefficient * smoothedCurrent;
                    }
                };

            }

            struct StencilSmoother : public detail::StencilSmoother<spatialDims>
            {
                static acclib::traits::PropertyTree describeProperties()
                {
                    acclib::traits::PropertyTree propertyList("name", "StencilSmoother");
                    propertyList["param"] = "period=1;numPasses=1;compensator=false";
                    return propertyList;
                }
            };

        }
    }

    namespace traits
    {
        template<>
        struct HaloOf<fields::currentFilter::StencilSmoother>
        {
        private:
            using InterpolationType = fields::currentFilter::StencilSmoother;

        public:
            using LowerHalo = typename InterpolationType::LowerHalo;
            using UpperHalo = typename InterpolationType::UpperHalo;
        };

    }
}
