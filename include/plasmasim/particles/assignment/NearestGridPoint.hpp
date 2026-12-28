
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
                struct NGP
                {
                    static constexpr uint32_t support = 1;

                    template<uint32_t T_size>
                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x) const
                    {
                        static_assert(T_size >= 1);
                        acclib::memory::Array<scalar_X, T_size> pointWeights;
                        pointWeights[0] = 1.0_X;
                        return pointWeights;
                    }
                };

            }

            struct NGP
            {
                static constexpr uint32_t depositShapeOrder = detail::NGP::support - 1u;

                struct ChargeDepositShape : public detail::NGP
                {
                    static constexpr int begin = 0;
                    static constexpr int end = 1;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {

                        bool const within_half = -0.5_X <= x && x < 0.5_X;

                        return scalar_X(within_half);
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const xx, bool const isNeighborCell) const
                    {
                        scalar_X x = isNeighborCell ? xx - 1.0_X : xx;

                        auto pointWeights = detail::NGP::gridWeights<support + 1>(x);

                        pointWeights[1] = isNeighborCell ? pointWeights[0] : 0.0_X;
                        pointWeights[0] = isNeighborCell ? 0.0_X : pointWeights[0];

                        return pointWeights;
                    }
                };

                struct ChargeDepositOnSupport : public detail::NGP
                {
                    static constexpr int begin = 0;
                    static constexpr int end = 0;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const) const
                    {
                        return 1.0_X;
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x, [[maybe_unused]] bool const isNeighborCell) const
                    {
                        return detail::NGP::gridWeights<support>(x);
                    }
                };
            };

        }
    }
}
