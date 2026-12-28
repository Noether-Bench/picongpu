
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/wideStencil/WideDifference_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor_iface.hpp"

#include <acclib/math/Vector.hpp>
#include <acclib/meta/TypeAccessors.hpp>

#include <cstdint>

#include <plasmasim/fields/EmFieldSolver/wideStencil/StencilWeights.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace highOrder
            {
                namespace detail
                {
                    template<
                        uint32_t T_lowerWidth,
                        uint32_t T_upperWidth,
                        uint32_t T_stencilWidth,
                        uint32_t T_axisIdx>
                    struct GeneralHighOrderDifference
                    {
                        using LowerHalo = typename acclib::math::CT::mul<
                            typename acclib::math::CT::make_IntFilled<spatialDims, T_lowerWidth>::type,
                            typename acclib::math::CT::make_UnitVector<spatialDims, T_axisIdx, int>::type>::type;

                        using UpperHalo = typename acclib::math::CT::mul<
                            typename acclib::math::CT::make_IntFilled<spatialDims, T_upperWidth>::type,
                            typename acclib::math::CT::make_UnitVector<spatialDims, T_axisIdx, int>::type>::type;

                        template<typename T_FieldView>
                        HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                        {
                            StencilCoefficients<T_stencilWidth> const weights{};

                            auto stencilSum = weights[0] * ringDifference(data, 0);

                            for(uint32_t l = 1u; l < T_stencilWidth; ++l)
                                stencilSum += weights[l] * ringDifference(data, static_cast<int32_t>(l));

                            return stencilSum / sim.scaledUnits.getCellExtent()[T_axisIdx];
                        }

                        using CellOffset = acclib::NdVector<spatialDims>;

                        static constexpr int32_t lowStart
                            = static_cast<int32_t>(T_upperWidth) - static_cast<int32_t>(T_stencilWidth);
                        static constexpr int32_t highStart
                            = static_cast<int32_t>(T_stencilWidth) - static_cast<int32_t>(T_lowerWidth);

                        //! difference of the two samples at distance ring outside the innermost pair
                        template<typename T_FieldView>
                        HOST_DEVICE_INLINE static auto ringDifference(T_FieldView const& data, int32_t const ring)
                        {
                            auto const sampleAt = [&data](int32_t const shift) -> decltype(auto)
                            {
                                auto offset = CellOffset{};
                                offset[T_axisIdx] = shift;
                                return data(offset);
                            };
                            return sampleAt(highStart + ring) - sampleAt(lowStart - ring);
                        }
                    };
                }

                template<uint32_t T_stencilWidth, uint32_t T_axisIdx>
                using ForwardDifferenceFunctor
                    = detail::GeneralHighOrderDifference<T_stencilWidth - 1, T_stencilWidth, T_stencilWidth, T_axisIdx>;


                template<uint32_t T_stencilWidth, uint32_t T_axisIdx>
                using BackwardDifferenceFunctor
                    = detail::GeneralHighOrderDifference<T_stencilWidth, T_stencilWidth - 1, T_stencilWidth, T_axisIdx>;

            }
        }

        namespace finiteDiff
        {
            namespace traits
            {
                template<uint32_t T_stencilWidth, uint32_t T_axisIdx>
                struct DifferenceFunctor<emSchemes::highOrder::Forward<T_stencilWidth>, T_axisIdx>
                    : acclib::meta::accessors::Identity<
                          emSchemes::highOrder::ForwardDifferenceFunctor<T_stencilWidth, T_axisIdx>>
                {
                };

                template<uint32_t T_stencilWidth, uint32_t T_axisIdx>
                struct DifferenceFunctor<emSchemes::highOrder::Backward<T_stencilWidth>, T_axisIdx>
                    : acclib::meta::accessors::Identity<
                          emSchemes::highOrder::BackwardDifferenceFunctor<T_stencilWidth, T_axisIdx>>
                {
                };


            }
        }
    }
}
