
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/pusher_param.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace particlePusherConstantField
    {
        struct ScaledParam : public particleMoverAccelerationParam
        {
            static constexpr scalar_X PEAK_FIELDx = scalar_X(PEAK_FIELDx_SI / sim.unit.eFieldScale());
            static constexpr scalar_X PEAK_FIELDy = scalar_X(PEAK_FIELDy_SI / sim.unit.eFieldScale());
            static constexpr scalar_X PEAK_FIELDz = scalar_X(PEAK_FIELDz_SI / sim.unit.eFieldScale());

            static constexpr scalar_X FIELD_ON_DURATION
                = scalar_X(PUSH_DURATION_SI / sim.unit.time());
        };

        template<class MomentumVelocity, class LorentzFactor>
        struct ParticleMover
        {
            using LowerHalo = acclib::math::CT::make_IntFilled<spatialDims, 0>::type;
            using UpperHalo = acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const,
                T_EFieldSampler const,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const currentStep)
            {
                using ScaledParam = ::plasmasim::particlePusherConstantField::ScaledParam;

                scalar_X const weighting = particle[weighting_];
                scalar_X const mass = traits::attribute::particleMassOf(weighting, particle);
                scalar_X const charge = traits::attribute::weightedCharge(weighting, particle);

                using MomentumVector = momentum::type;
                MomentumVector stepMomentum = particle[momentum_];

                scalar_X const stepTime = sim.scaledUnits.getStepSize();

                vec3_X const eFieldScale(ScaledParam::PEAK_FIELDx, ScaledParam::PEAK_FIELDy, ScaledParam::PEAK_FIELDz);
                auto const bFieldScale = vec3_X::create(0._X);

                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type::value)
                    particle[fieldSampleB_] = bFieldScale;
                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type::value)
                    particle[fieldSampleE_] = eFieldScale;

                if(currentStep * sim.scaledUnits.getStepSize() <= ScaledParam::FIELD_ON_DURATION)
                    stepMomentum += charge * eFieldScale * stepTime;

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
                acclib::traits::PropertyTree propertyList("name", "Acceleration");
                return propertyList;
            }
        };
    }
}
