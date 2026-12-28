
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
                struct PCS
                {
                    static constexpr uint32_t support = 5;

                    template<uint32_t T_ring>
                    HOST_DEVICE_INLINE static scalar_X splinePiece(scalar_X const x)
                    {
                        static_assert(T_ring <= 2u);
                        if constexpr(T_ring == 0u)
                        {
                            scalar_X const quadratic_x = x * x;
                            return 115._X / 192._X + quadratic_x * (-5._X / 8._X + 1.0_X / 4.0_X * quadratic_x);
                        }
                        else if constexpr(T_ring == 1u)
                        {
                            return 1._X / 96._X
                                   * (55._X + 4._X * x * (5._X - 2._X * x * (15._X + 2._X * x * (-5._X + x))));
                        }
                        else
                        {
                            scalar_X const tmp = 5._X - 2._X * x;
                            scalar_X const quadratic_scratch = tmp * tmp;
                            scalar_X const quartic_scratch = quadratic_scratch * quadratic_scratch;

                            return 1._X / 384._X * quartic_scratch;
                        }
                    }

                    template<uint32_t T_size>
                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x) const
                    {
                        static_assert(T_size >= 5);
                        scalar_X const outerLeft = splinePiece<2>(math::abs(-2._X - x));
                        scalar_X const middleLeft = splinePiece<1>(math::abs(-1._X - x));
                        scalar_X const central = splinePiece<0>(math::abs(x));
                        scalar_X const outerRight = splinePiece<2>(2._X - x);

                        acclib::memory::Array<scalar_X, T_size> pointWeights;
                        pointWeights[0] = outerLeft;
                        pointWeights[1] = middleLeft;
                        pointWeights[2] = central;
                        pointWeights[3] = 1.0_X - (outerLeft + middleLeft + central + outerRight);
                        pointWeights[4] = outerRight;
                        return pointWeights;
                    }
                };

            }

            struct PCS
            {
                static constexpr uint32_t depositShapeOrder = detail::PCS::support - 1u;

                HOST_DEVICE_INLINE static uint32_t supportRing(scalar_X const distance)
                {
                    if(distance < 0.5_X)
                        return 0u;
                    if(distance < 1.5_X)
                        return 1u;
                    if(distance < 2.5_X)
                        return 2u;
                    return 3u;
                }

                struct ChargeDepositShape : public detail::PCS
                {
                    static constexpr int begin = -2;
                    static constexpr int end = 3;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);

                        scalar_X result(0.0);
                        if(supportRing(abs_offset) < 3u)
                            result = ChargeDepositOnSupport()(abs_offset);

                        return result;
                    }

                    template<typename T_Weights>
                    HOST_DEVICE_INLINE static void alignToCell(T_Weights& pointWeights, bool const isNeighborCell)
                    {
                        pointWeights[support] = isNeighborCell ? pointWeights[support - 1u] : 0.0_X;
                        for(uint32_t i = support - 1u; i > 0u; --i)
                            pointWeights[i] = isNeighborCell ? pointWeights[i - 1u] : pointWeights[i];
                        pointWeights[0] = isNeighborCell ? 0.0_X : pointWeights[0];
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const xx, bool const isNeighborCell) const
                    {
                        auto pointWeights = detail::PCS::gridWeights<support + 1>(isNeighborCell ? xx - 1.0_X : xx);
                        alignToCell(pointWeights, isNeighborCell);
                        return pointWeights;
                    }
                };

                struct ChargeDepositOnSupport : public detail::PCS
                {
                    static constexpr int begin = -2;
                    static constexpr int end = 2;

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const x) const
                    {
                        scalar_X const abs_offset = math::abs(x);

                        acclib::memory::Array<scalar_X, 3> ringValues;
                        ringValues[0] = splinePiece<0>(abs_offset);
                        ringValues[1] = splinePiece<1>(abs_offset);
                        ringValues[2] = splinePiece<2>(abs_offset);

                        uint32_t const ring = supportRing(abs_offset);
                        return ringValues[ring < 2u ? ring : 2u];
                    }

                    HOST_DEVICE_INLINE auto gridWeights(scalar_X const x, [[maybe_unused]] bool const isNeighborCell) const
                    {
                        return detail::PCS::gridWeights<support>(x);
                    }
                };
            };

        }
    }
}
