
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/pusher_param.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace particleMoverCrossField
    {
        template<class MomentumVelocity, class LorentzFactor>
        struct ParticleMover
        {
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

            using MomentumVector = momentum::type;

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

                MomentumVector const mom = particle[momentum_];

                auto const bFieldScale = bFieldSampler(pos);
                auto const eFieldScale = eFieldSampler(pos);

                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type::value)
                    particle[fieldSampleB_] = bFieldScale;
                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type::value)
                    particle[fieldSampleE_] = eFieldScale;
                scalar_X const stepTime = sim.scaledUnits.getStepSize();
                scalar_X const factor = 0.5 * charge * stepTime;

                MomentumVector const kicked = applyFieldKick(mom, eFieldScale, bFieldScale, factor, mass);
                MomentumVector const momentum_rotated = rotateAroundField(kicked, bFieldScale, factor, mass);

                particle[momentum_] = momentum_rotated;

                MomentumVelocity velocityFunctor;
                vec3_X const vel = velocityFunctor(momentum_rotated, mass);

                auto const cellExtent = sim.scaledUnits.getCellExtent();
                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    pos[d] += (vel[d] * stepTime) / cellExtent[d];
                }
            }

        private:
            template<typename T_EField, typename T_BField>
            HOST_DEVICE_INLINE static MomentumVector applyFieldKick(
                MomentumVector const& mom,
                T_EField const& eFieldScale,
                T_BField const& bFieldScale,
                scalar_X const factor,
                scalar_X const mass)
            {
                MomentumVelocity velocityFunctor;
                vec3_X const velocityBefore = velocityFunctor(mom, mass);
                MomentumVector const lorentzKicked
                    = mom + factor * (eFieldScale + acclib::math::cross(velocityBefore, bFieldScale));

                MomentumVector const kicked = lorentzKicked + factor * eFieldScale;
                return kicked;
            }

            template<typename T_BField>
            HOST_DEVICE_INLINE static MomentumVector rotateAroundField(
                MomentumVector const& kicked,
                T_BField const& bFieldScale,
                scalar_X const factor,
                scalar_X const mass)
            {
                LorentzFactor gamma;
                scalar_X const gammaKicked = gamma(kicked, mass);

                sqrt_CrossField::vec3_X const tau(factor / mass * bFieldScale);
                sqrt_CrossField::scalar_X const tauNormSq = acclib::math::euclideanNormSq(tau);
                sqrt_CrossField::scalar_X const mom_tau_dot
                    = acclib::math::dot(precisionConvert<sqrt_CrossField::scalar_X>(kicked), tau)
                      / precisionConvert<sqrt_CrossField::scalar_X>(sim.scaledUnits.getLightVelocity() * mass);
                sqrt_CrossField::scalar_X const sigma = gammaKicked * gammaKicked - tauNormSq;
                sqrt_CrossField::scalar_X const gamma_solved = math::sqrt(
                    sqrt_CrossField::scalar_X(0.5)
                    * (sigma + math::sqrt(sigma * sigma + sqrt_CrossField::scalar_X(4.0) * (tauNormSq + mom_tau_dot * mom_tau_dot))));
                vec3_X const t(tau * (scalar_X(1.0) / gamma_solved));
                scalar_X const s = scalar_X(1.0) / (scalar_X(1.0) + acclib::math::euclideanNormSq(t));
                MomentumVector const rotated
                    = s * (kicked + acclib::math::dot(kicked, t) * t + acclib::math::cross(kicked, t));
                return rotated;
            }

        public:
            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "Vay");
                return propertyList;
            }
        };
    }
}
