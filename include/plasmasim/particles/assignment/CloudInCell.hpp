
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
                struct CIC
                {
                    static constexpr uint32_t support = 2;

                    template<uint32_t T_size>
                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x) const
                    {
                        static_assert(T_size >= 2);
                        acclib::memory::Array<scalar_X, T_size> pointWeights;
                        pointWeights[0] = 1.0_X - x;
                        pointWeights[1] = x;

                        return pointWeights;
                    }
                };

            }

            struct CIC
            {
                static constexpr uint32_t depositShapeOrder = detail::CIC::support - 1u;

                struct ChargeDepositShape : public detail::CIC
                {
                    static constexpr int begin = 0;
                    static constexpr int end = 2;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);

                        bool const within_one = abs_offset < 1.0_X;
                        scalar_X const supportValue = 1.0_X - abs_offset;

                        scalar_X result(0.0);
                        if(within_one)
                            result = supportValue;

                        return result;
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const pos, bool const isNeighborCell) const
                    {
                        scalar_X x = isNeighborCell ? pos - 1.0_X : pos;

                        auto pointWeights = detail::CIC::gridWeights<support + 1>(x);

                        pointWeights[2] = isNeighborCell ? pointWeights[1] : 0.0_X;
                        pointWeights[1] = isNeighborCell ? pointWeights[0] : pointWeights[1];
                        pointWeights[0] = isNeighborCell ? 0.0_X : pointWeights[0];

                        return pointWeights;
                    }
                };

                struct ChargeDepositOnSupport : public detail::CIC
                {
                    static constexpr int begin = 0;
                    static constexpr int end = 1;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        return 1.0_X - math::abs(x);
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x, [[maybe_unused]] bool const isNeighborCell) const
                    {
                        return detail::CIC::gridWeights<support>(x);
                    }
                };
            };

        }
    }
}
