
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            class KinematicSnapshot
            {
            private:
                vec3_X location;
                vec3_X beta;
                scalar_X const mass;
                scalar_X gamma;
                scalar_X speedFraction;
                vec3_X const momentum;

            public:
                HOST_DEVICE_INLINE
                KinematicSnapshot(vec3_X const& startLocation, vec3_X const& initialMomentum, scalar_X const initialMass)
                    : location(startLocation)
                    , mass(initialMass)
                    , momentum(initialMomentum)
                {
                    scalar_X const massLightSpeedProduct = mass * plasmasim::sim.scaledUnits.getLightVelocity();
                    gamma = calcLorentzFactor(massLightSpeedProduct);
                    beta = calcVelocityFraction(massLightSpeedProduct);
                    speedFraction = math::sqrt((beta * beta).componentSum());
                }

                HOST_DEVICE_INLINE
                vec3_X getMomentumVector() const
                {
                    return momentum;
                }

                HOST_DEVICE_INLINE
                scalar_X getGammaTimesSpeed() const
                {
                    return gamma * speedFraction;
                }

                HOST_DEVICE_INLINE
                scalar_X getSpeed() const
                {
                    return speedFraction * plasmasim::sim.scaledUnits.getLightVelocity();
                }

                HOST_DEVICE_INLINE
                void propagate(scalar_X const& travelDistance)
                {
                    location += travelDistance * beta;
                }

                HOST_DEVICE_INLINE
                scalar_X getMomentumAzimuth() const
                {
                    return azimuthAroundY(momentum);
                }

                HOST_DEVICE_INLINE
                scalar_X getMomentumPolar() const
                {
                    scalar_X const momMagnitude = getMomentumMagnitude();
                    if(momMagnitude * momMagnitude <= momentum.y() * momentum.y())
                        return 0.0;
                    else
                        return plasmasim::math::acos(momentum.y() * (1.0 / momMagnitude));
                }

                HOST_DEVICE_INLINE
                scalar_X getMomentumMagnitude() const
                {
                    return plasmasim::math::sqrt(
                        momentum.x() * momentum.x() + momentum.y() * momentum.y() + momentum.z() * momentum.z());
                }

                HOST_DEVICE_INLINE
                scalar_X getRadialPosition() const
                {
                    return plasmasim::math::sqrt(location.x() * location.x() + location.z() * location.z());
                }

                HOST_DEVICE_INLINE
                scalar_X getPositionY() const
                {
                    return location.y();
                }

                HOST_DEVICE_INLINE
                scalar_X getPositionAzimuth() const
                {
                    return azimuthAroundY(location);
                }

            private:
                HOST_DEVICE_INLINE
                static scalar_X azimuthAroundY(vec3_X const& v)
                {
                    return plasmasim::math::atan2(v.x(), v.z()) + plasmasim::PI;
                }

                HOST_DEVICE_INLINE
                vec3_X calcVelocityFraction(scalar_X const massLightSpeedProduct) const
                {
                    return momentum * (1.0 / (massLightSpeedProduct * gamma));
                }

                HOST_DEVICE_INLINE
                scalar_X calcLorentzFactor(scalar_X const massLightSpeedProduct) const
                {
                    return plasmasim::math::sqrt(
                        1.0 + (momentum * momentum).componentSum() / (massLightSpeedProduct * massLightSpeedProduct));
                }
            };

        }
    }
}
