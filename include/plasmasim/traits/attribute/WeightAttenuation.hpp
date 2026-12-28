
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace traits
    {
        namespace attribute
        {
            template<typename T_ParticleRef>
            HOST_DEVICE_INLINE auto getAttenuatedWeight(T_ParticleRef const& particle)
            {
                using HasAttenuationFactor =
                    typename acclib::traits::TagPresence<T_ParticleRef, weightDampingScale>::type;
                if constexpr(HasAttenuationFactor::value)
                    return particle[weighting_] * particle[weightDampingScale_];
                return particle[weighting_];
            }

            template<typename T_ParticleRef>
            HOST_DEVICE_INLINE void attenuateWeight(T_ParticleRef& particle, scalar_X weightFloor, scalar_X const multiplier)
            {
                using HasAttenuationFactor =
                    typename acclib::traits::TagPresence<T_ParticleRef, weightDampingScale>::type;
                if constexpr(HasAttenuationFactor::value)
                    particle[weightDampingScale_] *= multiplier;
                else
                {
                    auto const priorWeight = particle[weighting_];
                    auto const candidateWeight = priorWeight * multiplier;
                    auto const clampedWeighting = math::max(candidateWeight, weightFloor);
                    particle[weighting_] = clampedWeighting;
                    particle[momentum_] *= clampedWeighting / priorWeight;
                }
            }

        }
    }
}
