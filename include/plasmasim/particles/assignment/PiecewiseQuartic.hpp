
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
                struct PQS
                {
                    static constexpr uint32_t support = 4;

                    template<bool T_central>
                    HOST_DEVICE_INLINE static scalar_X splineSegment(scalar_X const x)
                    {
                        if constexpr(T_central)
                        {
                            scalar_X const quadratic_x = x * x;
                            scalar_X const cube_x = quadratic_x * x;
                            return 1.0_X / 6.0_X * (4.0_X - 6.0_X * quadratic_x + 3.0_X * cube_x);
                        }
                        else
                        {
                            scalar_X const tmp = 2.0_X - x;
                            scalar_X const cube_scratch = tmp * tmp * tmp;
                            return 1.0_X / 6.0_X * cube_scratch;
                        }
                    }

                    template<uint32_t T_size>
                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x) const
                    {
                        static_assert(T_size >= 4);
                        scalar_X const lowerEdge = splineSegment<false>(math::abs(-1._X - x));
                        scalar_X const centre = splineSegment<true>(x);
                        scalar_X const upperEdge = splineSegment<false>(2._X - x);
                        scalar_X const rest = 1.0_X - (lowerEdge + centre + upperEdge);

                        acclib::memory::Array<scalar_X, T_size> pointWeights;
                        pointWeights[0] = lowerEdge;
                        pointWeights[1] = centre;
                        pointWeights[2] = rest;
                        pointWeights[3] = upperEdge;
                        return pointWeights;
                    }
                };

            }

            struct PQS
            {
                static constexpr uint32_t depositShapeOrder = detail::PQS::support - 1u;

                struct ChargeDepositShape : public detail::PQS
                {
                    static constexpr int begin = -1;
                    static constexpr int end = 3;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);
                        if(abs_offset < 2.0_X)
                            return ChargeDepositOnSupport()(abs_offset);
                        return scalar_X(0.0);
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const xx, bool const isNeighborCell) const
                    {
                        scalar_X x = isNeighborCell ? xx - 1.0_X : xx;

                        auto pointWeights = detail::PQS::gridWeights<support + 1>(x);

                        pointWeights[support] = 0.0_X;
                        if(isNeighborCell)
                        {
                            for(uint32_t i = support; i > 0u; --i)
                                pointWeights[i] = pointWeights[i - 1u];
                            pointWeights[0] = 0.0_X;
                        }

                        return pointWeights;
                    }
                };

                struct ChargeDepositOnSupport : public detail::PQS
                {
                    static constexpr int begin = -1;
                    static constexpr int end = 2;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);

                        bool const within_one = abs_offset < 1.0_X;
                        scalar_X const inner_val = splineSegment<true>(abs_offset);
                        scalar_X const mid_val = splineSegment<false>(abs_offset);

                        scalar_X result = mid_val;
                        if(within_one)
                            result = inner_val;

                        return result;

                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x, [[maybe_unused]] bool const isNeighborCell) const
                    {
                        return detail::PQS::gridWeights<support>(x);
                    }
                };
            };

        }
    }
}
