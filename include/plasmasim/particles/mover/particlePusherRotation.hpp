
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace particlePusherRotation
    {
        template<class MomentumVelocity, class LorentzFactor>
        struct ParticleMover
        {
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const bFieldSampler,
                T_EFieldSampler const eFieldSampler,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const)
            {
                scalar_X const weighting = particle[weighting_];
                scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);
                scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);

                using MomentumVector = momentum::type;
                MomentumVector const mom = particle[momentum_];

                auto const bFieldScale = bFieldSampler(pos);
                auto const eFieldScale = eFieldSampler(pos);

                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type::value)
                    particle[fieldSampleB_] = bFieldScale;
                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type::value)
                    particle[fieldSampleE_] = eFieldScale;

                scalar_X const stepTime = sim.scaledUnits.getStepSize();

                MomentumVector const electricHalfKick = scalar_X(0.5) * charge * eFieldScale * stepTime;
                MomentumVector const half_kicked = mom + electricHalfKick;

                vec3_X const t = rotationVector(half_kicked, bFieldScale, charge, mass, stepTime);
                MomentumVector const rotated_momentum = rotate(half_kicked, t);

                MomentumVector const stepMomentum = rotated_momentum + electricHalfKick;

                particle[momentum_] = stepMomentum;

                MomentumVelocity velocityFunctor;
                vec3_X const vel = velocityFunctor(stepMomentum, mass);
                vec3_X const extent = sim.scaledUnits.getCellExtent();

                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    pos[d] += (vel[d] * stepTime) / extent[d];
                }
            }

            template<typename T_BField>
            HOST_DEVICE_INLINE static vec3_X rotationVector(
                momentum::type const& halfKicked,
                T_BField const& bFieldScale,
                scalar_X const charge,
                scalar_X const mass,
                scalar_X const stepTime)
            {
                scalar_X const QoM = charge / mass;
                LorentzFactor gamma;
                scalar_X const gamma_inverse = scalar_X(1.0) / gamma(halfKicked, mass);
                vec3_X const t = scalar_X(0.5) * QoM * bFieldScale * gamma_inverse * stepTime;
                return t;
            }

            HOST_DEVICE_INLINE static momentum::type rotate(momentum::type const& halfKicked, vec3_X const& t)
            {
                auto s = scalar_X(2.0) * t * (scalar_X(1.0) / (scalar_X(1.0) + acclib::math::euclideanNormSq(t)));

                momentum::type const halfRotated = halfKicked + acclib::math::cross(halfKicked, t);
                momentum::type const rotated = halfKicked + acclib::math::cross(halfRotated, s);
                return rotated;
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "RotatePusher");
                return propertyList;
            }
        };
    }
}
