
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/algorithms/math.hpp>

#include <cmath>
#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace highOrder
            {
                template<uint32_t T_stencilWidth>
                struct StencilCoefficients
                {
                    HOST_DEVICE_INLINE constexpr StencilCoefficients()
                    {
                        weights[0] = centralWeight();

                        for(uint32_t l = 1u; l < T_stencilWidth; ++l)
                            weights[l] = recurrenceRatio(l);

                        for(uint32_t l = 1u; l < T_stencilWidth; ++l)
                            weights[l] = weights[l] * weights[l - 1];
                    }

                    HOST_DEVICE_INLINE constexpr scalar_X operator[](uint32_t const l) const
                    {
                        ACCLIB_ASSERT_MSG(l < T_stencilWidth, "NUMBER_OF_COEFFICIENTS_IS_LIMITED_BY_NUMBER_OF_NEIGHBORS");
                        return weights[l];
                    }

                private:
                    HOST_DEVICE_INLINE constexpr scalar_X centralWeight() const
                    {
                        namespace mathAlias = acclib::math;
                        return 4.0_X * T_stencilWidth
                               * mathAlias::constPow(
                                   (factorial(2 * T_stencilWidth)
                                    / scalar_X(
                                        mathAlias::constPow(2.0_X, 2u * T_stencilWidth)
                                        * mathAlias::constPow(factorial(T_stencilWidth), 2u))),
                                   2u);
                    }

                    HOST_DEVICE_INLINE constexpr scalar_X recurrenceRatio(uint32_t const l) const
                    {
                        namespace mathAlias = acclib::math;
                        return -1.0_X * mathAlias::constPow(scalar_X(l) - 0.5_X, 2u) * (T_stencilWidth - l)
                               / scalar_X(T_stencilWidth + l) / scalar_X(mathAlias::constPow(scalar_X(l) + 0.5_X, 2u));
                    }

                    HOST_DEVICE_INLINE constexpr uint32_t factorial(uint32_t const n) const
                    {
                        uint32_t product = 1u;
                        for(uint32_t k = 2u; k <= n; ++k)
                            product *= k;
                        return product;
                    }

                    scalar_X weights[T_stencilWidth];
                };
            }
        }
    }
}
