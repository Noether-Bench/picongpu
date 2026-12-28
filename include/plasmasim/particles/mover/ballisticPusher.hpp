
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace ballisticPusher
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

                using MomentumVector = momentum::type;
                MomentumVector const mom = particle[momentum_];

                auto const bFieldScale = bFieldSampler(pos);
                auto const eFieldScale = eFieldSampler(pos);

                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type::value)
                    particle[fieldSampleB_] = bFieldScale;
                if constexpr(acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type::value)
                    particle[fieldSampleE_] = eFieldScale;

                MomentumVelocity velocityFunctor;
                MomentumVector const vel = velocityFunctor(mom, mass);


                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    pos[d] += (vel[d] * sim.scaledUnits.getStepSize()) / sim.scaledUnits.getCellExtent()[d];
                }
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "other");
                propertyList["param"] = "free streaming";
                return propertyList;
            }
        };
    }
}
