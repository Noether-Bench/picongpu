
#pragma once

#include "utilities.hpp"
#include <acclib/math/Vector.hpp>
#include "VectorAliases.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            struct SeriesExpansion
            {

                HOST_DEVICE_INLINE plasmasim::scalar_64 operator()(plasmasim::scalar_64 x) const
                {
                    plasmasim::scalar_64 const x2 = (x * x);
                    return x * (leadingOrders(x) + x2 * higherOrders(x, x2));
                }

            private:
                HOST_DEVICE_INLINE static plasmasim::scalar_64 leadingOrders(plasmasim::scalar_64 const x)
                {
                    return 0.5 + 0.125 * x;
                }

                HOST_DEVICE_INLINE static plasmasim::scalar_64 higherOrders(plasmasim::scalar_64 const x, plasmasim::scalar_64 const x2)
                {
                    return 0.0625 + (0.0390625 * x + 0.02734375 * x2);
                }
            };

        }
    }
}

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            class When
            {

            public:
                enum
                {
                    first = 0u,
                    now = 1u,
                    old = 2u,
                    older = 3u
                };
            };

            class KinematicSnapshot : protected SeriesExpansion
            {
            public:

                enum
                {
                    position_start = When::now,
                    impulse_start = When::now,
                    beta_start = When::first
                };

                vector_default const impulse_now;
                vector_default const impulse_prev;
                vector_default const position_now;
                plasmasim::scalar_X const mass;

            public:

                HOST_DEVICE_INLINE KinematicSnapshot(
                    vector_default const& positionNow_set,
                    vector_default const& impulseOld_set,
                    vector_default const& impulseNow_set,
                    plasmasim::scalar_X const mass_input)
                    : impulse_now(impulseNow_set)
                    , impulse_prev(impulseOld_set)
                    , position_now(positionNow_set)
                    , mass(mass_input)
                {
                }


                template<unsigned int when>
                HOST_DEVICE_INLINE vector_double getPositionAt(void) const
                {
                    static_assert(when == When::now, "only the current position is stored");
                    return position_now;
                }

                template<unsigned int when>
                HOST_DEVICE_INLINE vector_double getMomentumVector(void) const
                {
                    if constexpr(when == When::now)
                        return impulse_now;
                    else
                    {
                        static_assert(when == When::old, "only the current and the previous momentum are stored");
                        return impulse_prev;
                    }
                }


                template<unsigned int when>
                HOST_DEVICE_INLINE vector_double getVelocityFraction(void) const
                {
                    return calcVelocityFraction(getMomentumVector<when>());
                }


                template<unsigned int when>
                HOST_DEVICE_INLINE plasmasim::scalar_64 getLorentzFactor(void) const
                {
                    return calcLorentzFactor(getMomentumVector<when>());
                }

                template<unsigned int when>
                HOST_DEVICE_INLINE plasmasim::scalar_64 getInvLorentzSquared(void) const
                {
                    return calcInvLorentzSquared(getMomentumVector<when>());
                }

                template<unsigned int when>
                HOST_DEVICE_INLINE plasmasim::scalar_64 getCosAngle(vector_double const& n) const
                {
                    vector_double const beta = getVelocityFraction<when>();
                    return calcCosAngle(beta, n);
                }


            private:

                HOST_DEVICE_INLINE auto restMomentum() const
                {
                    return mass * plasmasim::sim.scaledUnits.getLightVelocity();
                }

                HOST_DEVICE_INLINE vector_double calcVelocityFraction(vector_default const& momentum) const
                {
                    plasmasim::scalar_32 const lorentzGamma1 = calcLorentzFactor(momentum);
                    return momentum * (1.0 / (restMomentum() * lorentzGamma1));
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 calcLorentzFactor(vector_default const& momentum) const
                {
                    plasmasim::scalar_32 const x = ionMath::square<vector_default, plasmasim::scalar_32>(
                        momentum * (1.0 / restMomentum()));
                    return plasmasim::math::sqrt(1.0 + x);
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 calcInvLorentzSquared(vector_default const& momentum) const
                {
                    plasmasim::scalar_32 const RestMomentum = restMomentum();
                    return RestMomentum / (RestMomentum + (ionMath::square<vector_default, plasmasim::scalar_32>(momentum)) / RestMomentum);
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 calcCosAngle(vector_double const& beta, vector_double const& n) const
                {
                    return (n * beta) / (std::sqrt(beta * beta));
                }


                HOST_DEVICE_INLINE plasmasim::scalar_64 taylorSeriesValue(void) const
                {
                    plasmasim::scalar_64 const x = getInvLorentzSquared<When::now>();
                    return SeriesExpansion()(x);
                }

            };

        }
    }
}
