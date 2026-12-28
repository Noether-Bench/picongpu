
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/pusher_param.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace particleMoverRelativistic
    {
        template<typename MomentumVelocity, typename LorentzFactor>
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

                namespace sqrt_volume = sqrt_Relativistic;

                auto const rotationAxis = [mass](sqrt_volume::vec3_X const& momentum, sqrt_volume::vec3_X const& tau)
                {
                    LorentzFactor gamma;
                    sqrt_volume::scalar_X const gammaBefore = gamma(momentum, mass);
                    sqrt_volume::scalar_X const tauSquared = acclib::math::euclideanNormSq(tau);
                    sqrt_volume::scalar_X const sigma = acclib::math::norm(gammaBefore) - tauSquared;
                    sqrt_volume::scalar_X const mom_tau_dot
                        = acclib::math::dot(momentum, tau)
                          / precisionConvert<sqrt_volume::scalar_X>(mass * sim.scaledUnits.getLightVelocity());

                    sqrt_volume::scalar_X const gamma_rotated = math::sqrt(
                        sqrt_volume::scalar_X(0.5)
                        * (sigma
                           + math::sqrt(
                               acclib::math::norm(sigma) + sqrt_volume::scalar_X(4.0) * (tauSquared + acclib::math::norm(mom_tau_dot)))));

                    sqrt_volume::vec3_X const axis = tau / gamma_rotated;
                    return axis;
                };

                auto const rotate = [](sqrt_volume::vec3_X const& momentum, sqrt_volume::vec3_X const& axis)
                {
                    sqrt_volume::scalar_X const s
                        = sqrt_volume::scalar_X(1.0) / (sqrt_volume::scalar_X(1.0) + acclib::math::euclideanNormSq(axis));
                    sqrt_volume::vec3_X const rotated
                        = s * (momentum + acclib::math::dot(momentum, axis) * axis + acclib::math::cross(momentum, axis));
                    return rotated;
                };

                MomentumVector const electricHalfKick = scalar_X(0.5) * charge * eFieldScale * stepTime;
                sqrt_volume::vec3_X const half_kicked = precisionConvert<sqrt_volume::scalar_X>(mom + electricHalfKick);

                sqrt_volume::vec3_X const tau
                    = precisionConvert<sqrt_volume::scalar_X>(scalar_X(0.5) * bFieldScale * charge * stepTime / mass);

                sqrt_volume::vec3_X const rotation_vector = rotationAxis(half_kicked, tau);
                sqrt_volume::vec3_X const rotated_momentum = rotate(half_kicked, rotation_vector);

                MomentumVector const mom_increment_b = precisionConvert<scalar_X>(acclib::math::cross(rotated_momentum, rotation_vector));
                MomentumVector const mom_increment = electricHalfKick + mom_increment_b;

                MomentumVector const stepMomentum = precisionConvert<scalar_X>(rotated_momentum) + mom_increment;

                particle[momentum_] = stepMomentum;

                MomentumVelocity velocityFunctor;

                vec3_X const vel = velocityFunctor(stepMomentum, mass);

                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    pos[d] += (vel[d] * stepTime) / sim.scaledUnits.getCellExtent()[d];
                }
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "other:Higuera-Cary");
                return propertyList;
            }
        };

    }
}
