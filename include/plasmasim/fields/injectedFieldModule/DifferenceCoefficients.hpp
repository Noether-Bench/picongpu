
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/wideStencil/WideDifference.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/LowDispersionDifference.hpp"

#include <acclib/math/Vector.hpp>

#include <cstdint>
#include <type_traits>

#include <acclib/math/vector/compile-time/Vector.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace detail
            {
                //! coefficients of a difference stencil, one per tap offset along each axis
                template<typename T_Size>
                struct CoefficientTable
                {
                    using Size = T_Size;

                    static constexpr uint32_t count = Size::x::value * Size::y::value * Size::z::value;

                    scalar_X value[count];

                    HOST_DEVICE_INLINE static uint32_t linearIdx(acclib::NdVector<3> const& idx)
                    {
                        return (idx.z() * Size::y::value + idx.y()) * Size::x::value + idx.x();
                    }

                    HOST_DEVICE_INLINE scalar_X at(acclib::NdVector<3> const& idx) const
                    {
                        return value[linearIdx(idx)];
                    }

                    void fill(scalar_X const coefficient)
                    {
                        for(uint32_t n = 0u; n < count; n++)
                            value[n] = coefficient;
                    }

                    //! set the coefficient of the tap the given number of cells along one axis
                    void setAlong(uint32_t const axis, uint32_t const offset, scalar_X const coefficient)
                    {
                        auto idx = acclib::NdVector<3>::create(0);
                        idx[axis] = offset;
                        value[linearIdx(idx)] = coefficient;
                    }
                };

                template<typename T_DifferenceFunctor, uint32_t T_normalDim>
                struct DifferenceCoefficients : CoefficientTable<acclib::math::CT::make_IntFilled<3, 1>::type>
                {
                    DifferenceCoefficients()
                    {
                        value[0] = 1.0_X;
                    }
                };

                template<uint32_t T_lowerWidth, uint32_t T_upperWidth, uint32_t T_stencilWidth, uint32_t T_normalDim>
                struct DifferenceCoefficients<
                    emSchemes::highOrder::detail::
                        GeneralHighOrderDifference<T_lowerWidth, T_upperWidth, T_stencilWidth, T_normalDim>,
                    T_normalDim>
                    : CoefficientTable<typename acclib::math::CT::Assign<
                          acclib::math::CT::make_IntFilled<3, 1>::type::vector_self,
                          std::integral_constant<int, T_normalDim>,
                          std::integral_constant<int, T_stencilWidth>>::type>
                {
                    DifferenceCoefficients()
                    {
                        emSchemes::highOrder::StencilCoefficients<T_stencilWidth> weights;
                        // all taps lie along the normal axis, so they are stored one after another
                        for(uint32_t i = 0; i < T_stencilWidth; i++)
                            this->value[i] = weights[i];
                    }
                };

                template<uint32_t T_spurFreeDirection, uint32_t T_normalDim>
                struct DifferenceCoefficients<
                    emSchemes::spurFree::DifferenceFunctor<T_spurFreeDirection, T_normalDim>,
                    T_normalDim>
                    : CoefficientTable<std::conditional_t<
                          T_spurFreeDirection == T_normalDim,
                          typename acclib::math::CT::make_IntFilled<3, 2>::type,
                          typename acclib::math::CT::Assign<
                              acclib::math::CT::make_IntFilled<3, 1>::type::vector_self,
                              std::integral_constant<int, T_spurFreeDirection>,
                              std::integral_constant<int, 2>>::type>>
                {
                    DifferenceCoefficients()
                    {
                        if constexpr(T_spurFreeDirection == T_normalDim)
                        {
                            constexpr uint32_t axis0 = T_normalDim;
                            constexpr uint32_t axis1 = (axis0 + 1) % 3;
                            constexpr uint32_t axis2 = (axis0 + 2) % 3;
                            auto const cellExtent = sim.scaledUnits.getCellExtent();
                            auto const lightVelocity = sim.scaledUnits.getLightVelocity();
                            auto const stepSize = sim.scaledUnits.getStepSize();
                            scalar_64 const courantInv = cellExtent[axis0] / (lightVelocity * stepSize);
                            scalar_64 const boostCoefficient
                                = courantInv
                                  * math::sin(
                                      acclib::math::Pi<scalar_64>::halfPi * scalar_64(lightVelocity) * scalar_64(stepSize)
                                      / scalar_64(cellExtent[axis0]));
                            auto const delta = static_cast<scalar_X>(0.25 * (1.0 - boostCoefficient * boostCoefficient));
                            scalar_64 const cellRatio1 = axis1 < spatialDims ? cellExtent[axis0] / cellExtent[axis1] : 0.0;
                            scalar_64 const cellRatio2 = axis2 < spatialDims ? cellExtent[axis0] / cellExtent[axis2] : 0.0;
                            scalar_64 const neighborWeight1 = 0.125 * cellRatio1 * cellRatio1;
                            scalar_64 const neighborWeight2 = 0.125 * cellRatio2 * cellRatio2;
                            auto const alpha = static_cast<scalar_X>(1.0 - 2.0 * neighborWeight1 - 2.0 * neighborWeight2 - 3.0 * delta);
                            this->fill(0.0_X);
                            this->value[0] = alpha;
                            this->setAlong(axis0, 1u, delta);
                            this->setAlong(axis1, 1u, neighborWeight1);
                            this->setAlong(axis2, 1u, neighborWeight2);
                        }
                        else
                        {
                            constexpr scalar_X beta = 0.125_X;
                            constexpr scalar_X alpha = 1.0_X - 2.0_X * beta;
                            this->value[0] = alpha;
                            this->setAlong(T_spurFreeDirection, 1u, beta);
                        }
                    }
                };

            }
        }
    }
}
