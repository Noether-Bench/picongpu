
#pragma once

#include "particle.hpp"

#include <iostream>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {

            class TimeAccessFailure
            {
            public:
                TimeAccessFailure(void)
                {
                }
            };

            struct DopplerDenominator
            {
                HOST_DEVICE_INLINE plasmasim::scalar_32 operator()(KinematicSnapshot const& particle, vector_double const& n) const
                {
                    plasmasim::scalar_64 const inv_lorentz_squared(particle.getInvLorentzSquared<When::now>());

                    if(inv_lorentz_squared < plasmasim::LORENTZ_INV_SQUARE_EMISSION_THRESH)
                        return seriesApproximation(particle, n, inv_lorentz_squared);
                    return directForm(particle, n);
                }

            private:
                HOST_DEVICE_INLINE static plasmasim::scalar_64 directForm(KinematicSnapshot const& particle, vector_double const& n)
                {
                    vector_double const beta(particle.getVelocityFraction<When::now>());
                    return (1.0 - beta * n);
                }

                HOST_DEVICE_INLINE static plasmasim::scalar_64 seriesApproximation(
                    KinematicSnapshot const& particle,
                    vector_double const& n,
                    plasmasim::scalar_64 const inv_lorentz_squared)
                {
                    plasmasim::scalar_64 const cos_angle(particle.getCosAngle<When::now>(n));
                    return cos_angle * SeriesExpansion()(inv_lorentz_squared) + (1.0 - cos_angle);
                }
            };

            template<typename ScalarFunctor>
            struct DirectSumMethod
            {
                HOST_DEVICE_INLINE vector_double
                operator()(KinematicSnapshot const& particle, vector_double const& n, plasmasim::scalar_64 const time_step) const
                {
                    vector_double const beta(particle.getVelocityFraction<When::now>());
                    vector_double const beta_derivative(velocityChangeRate(particle, beta, time_step));
                    plasmasim::scalar_64 const factor(dopplerWeight(particle, n));
                    return transverseAcceleration(n, beta, beta_derivative) * factor;
                }

            private:
                HOST_DEVICE_INLINE static vector_double transverseAcceleration(
                    vector_double const& n,
                    vector_double const& beta,
                    vector_double const& beta_derivative)
                {
                    return n % ((n - beta) % beta_derivative);
                }

                HOST_DEVICE_INLINE static vector_double velocityChangeRate(
                    KinematicSnapshot const& particle,
                    vector_double const& beta,
                    plasmasim::scalar_64 const time_step)
                {
                    return (beta - particle.getVelocityFraction<When::now + 1>()) / time_step;
                }

                HOST_DEVICE_INLINE static plasmasim::scalar_64 dopplerWeight(
                    KinematicSnapshot const& particle,
                    vector_double const& n)
                {
                    ScalarFunctor const exponent;
                    return exponent(1.0 / (DopplerDenominator()(particle, n)));
                }
            };

            typedef DirectSumMethod<ionMath::Square<plasmasim::scalar_64>> SquaredDirectSum;


        }
    }
}
