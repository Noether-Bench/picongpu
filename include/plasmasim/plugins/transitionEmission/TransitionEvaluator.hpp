
#pragma once

#include "KinematicSnapshot.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            using phasor_X = alpaka::Complex<scalar_X>;
            using complex_double = alpaka::Complex<scalar_64>;

            scalar_X const DENOMINATOR_FLOOR = 1.e-7;

            HOST_DEVICE_INLINE
            phasor_X noEmissionExponent()
            {
                return phasor_X(-1.0, 0.0);
            }

            HOST_DEVICE_INLINE
            bool isNoEmissionExponent(phasor_X const& exponent)
            {
                return exponent.real() == -1.0;
            }

            class TransitionEvaluator
            {
            private:
                transitionEmission::KinematicSnapshot const& particle;
                vec3_X const& viewDirection;

                scalar_X ptclImpulseSinPolar;
                scalar_X ptclImpulseCosPolar;
                scalar_X const ptclImpulseAzimuth;
                scalar_X ptclImpulseSinAzimuth;
                scalar_X ptclImpulseCosAzimuth;
                scalar_X viewSinPolar;
                scalar_X viewCosPolar;
                scalar_X const viewAzimuth;
                scalar_X const properVel;
                scalar_X const properVelSq;
                scalar_X const ptclSqrtOnePlusProperVelSq;

            public:
                HOST_DEVICE_INLINE
                TransitionEvaluator(transitionEmission::KinematicSnapshot const& particleInput, vec3_X const& viewDirection)
                    : particle(particleInput)
                    , viewDirection(viewDirection)
                    , ptclImpulseAzimuth(particle.getMomentumAzimuth())
                    ,
                    viewAzimuth(plasmasim::math::atan2(viewDirection.z(), viewDirection.x()) + plasmasim::PI)
                    , properVel(particle.getGammaTimesSpeed())
                    , properVelSq(properVel * properVel)
                    , ptclSqrtOnePlusProperVelSq(plasmasim::math::sqrt(1 + properVelSq))
                {
                    acclib::math::sincos(particle.getMomentumPolar(), ptclImpulseSinPolar, ptclImpulseCosPolar);
                    acclib::math::sincos(ptclImpulseAzimuth - viewAzimuth, ptclImpulseSinAzimuth, ptclImpulseCosAzimuth);

                    scalar_X const viewPolar = plasmasim::math::acos(viewDirection.y());

                    acclib::math::sincos(viewPolar, viewSinPolar, viewCosPolar);
                }

                HOST_DEVICE_INLINE
                scalar_X calcPerpendicularEnergy() const
                {
                    scalar_X const a = properVelSq * ptclImpulseCosPolar * ptclImpulseSinPolar * ptclImpulseSinAzimuth * viewCosPolar;

                    return a / clampedDenominator();
                }

                HOST_DEVICE_INLINE
                scalar_X calcParallelEnergy() const
                {
                    scalar_X const a = properVel * ptclImpulseCosPolar;
                    scalar_X const b = properVel * ptclImpulseSinPolar * ptclImpulseCosAzimuth;
                    scalar_X const c = ptclSqrtOnePlusProperVelSq * viewSinPolar;

                    return a * (b - c) / clampedDenominator();
                }

                HOST_DEVICE_INLINE
                phasor_X calcTransitionExponent() const
                {
                    if(math::abs(ptclImpulseCosPolar) <= DENOMINATOR_FLOOR)
                        return noEmissionExponent();

                    scalar_X const a = viewSinPolar * ptclImpulseSinPolar * math::cos(ptclImpulseAzimuth - viewAzimuth);
                    scalar_X const b = -(particle.getPositionY())
                                      * (1 / particle.getSpeed() - a / sim.scaledUnits.getLightVelocity()) / (ptclImpulseCosPolar);
                    scalar_X const c
                        = -viewSinPolar * particle.getRadialPosition() * math::cos(particle.getPositionAzimuth() - viewAzimuth);

                    phasor_X const termParallel = phasor_X(0.0, b);
                    phasor_X const termPerpendicular = phasor_X(0.0, c);
                    return termParallel + termPerpendicular;
                }

            private:
                HOST_DEVICE_INLINE
                scalar_X clampedDenominator() const
                {
                    scalar_X const x
                        = ptclSqrtOnePlusProperVelSq - properVel * ptclImpulseSinPolar * ptclImpulseCosAzimuth * viewSinPolar;
                    scalar_X const y = properVel * ptclImpulseCosPolar * viewCosPolar;

                    scalar_X denominator = x * x - y * y;

                    if(math::abs(denominator) < DENOMINATOR_FLOOR)
                    {
                        if(denominator < 0.0)
                            denominator = -DENOMINATOR_FLOOR;
                        else
                            denominator = DENOMINATOR_FLOOR;
                    }
                    return denominator;
                }
            };

            HOST_DEVICE_INLINE
            phasor_X calcTransitionFactor(phasor_X const exponent, scalar_X const angFreq)
            {
                bool const isSentinelExponent = isNoEmissionExponent(exponent);
                return scalar_X(isSentinelExponent) * phasor_X(0.0, 0.0)
                       + scalar_X(!isSentinelExponent) * phasor_X(math::exp(exponent * angFreq));
            }

        }
    }
}
