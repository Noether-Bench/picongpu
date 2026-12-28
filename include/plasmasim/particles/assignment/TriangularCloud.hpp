

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>
#include <acclib/memory/Array.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace shapes
        {
            namespace detail
            {
                struct TSC
                {
                    static constexpr uint32_t support = 3;

                    template<uint32_t T_segment>
                    HOST_DEVICE_INLINE static scalar_X segment(scalar_X const x)
                    {
                        static_assert(T_segment <= 1u);
                        if constexpr(T_segment == 0u)
                        {
                            scalar_X const quadratic_x = x * x;
                            return 0.75_X - quadratic_x;
                        }
                        else
                        {
                            scalar_X const tmp = 3.0_X / 2.0_X - x;
                            scalar_X const quadratic_scratch = tmp * tmp;
                            return 0.5_X * quadratic_scratch;
                        }
                    }

                    HOST_DEVICE_INLINE static scalar_X supportValue(scalar_X const distance)
                    {
                        return distance < 0.5_X ? segment<0>(distance) : segment<1>(distance);
                    }

                    template<uint32_t T_size>
                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x) const
                    {
                        static_assert(T_size >= 3);
                        scalar_X const left = segment<1>(math::abs(-1._X - x));
                        scalar_X const centre = segment<0>(math::abs(x));

                        acclib::memory::Array<scalar_X, T_size> pointWeights;
                        pointWeights[0] = left;
                        pointWeights[1] = centre;
                        pointWeights[2] = 1.0_X - (left + centre);
                        return pointWeights;
                    }
                };

            }

            struct TSC
            {
                static constexpr uint32_t depositShapeOrder = detail::TSC::support - 1u;

                struct ChargeDepositShape : public detail::TSC
                {
                    static constexpr int begin = -1;
                    static constexpr int end = 2;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);

                        scalar_X result(0.0);
                        if(abs_offset < 1.5_X)
                            result = supportValue(abs_offset);

                        return result;
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const xx, bool const isNeighborCell) const
                    {
                        scalar_X x = isNeighborCell ? xx - 1.0_X : xx;
                        auto const cellWeights = detail::TSC::gridWeights<support>(x);

                        acclib::memory::Array<scalar_X, support + 1> pointWeights;
                        pointWeights[0] = 0.0_X;
                        pointWeights[support] = 0.0_X;

                        uint32_t const first = isNeighborCell ? 1u : 0u;
                        for(uint32_t i = 0u; i < support; ++i)
                            pointWeights[first + i] = cellWeights[i];

                        return pointWeights;
                    }
                };

                struct ChargeDepositOnSupport : public detail::TSC
                {
                    static constexpr int begin = -1;
                    static constexpr int end = 1;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        return supportValue(math::abs(x));
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x, [[maybe_unused]] bool const isNeighborCell) const
                    {
                        return detail::TSC::gridWeights<support>(x);
                    }
                };
            };

        }
    }
}
