
#pragma once

#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/energetics/ParticleEnergy_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                namespace detail
                {
                    struct KinematicState
                    {
                        vec3_X momentum;
                        scalar_X mass;
                    };

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X weightedMassOf(T_ParticleRef& particle)
                    {
                        scalar_X const weighting = particle[weighting_];
                        return plasmasim::traits::attribute::particleMassOf(weighting, particle);
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE KinematicState kinematicStateOf(T_ParticleRef& particle)
                    {
                        vec3_X const mom = particle[momentum_];
                        scalar_X const mass = weightedMassOf(particle);
                        return KinematicState{mom, mass};
                    }
                }

                template<class T_ParticleRef>
                DEVICE_INLINE scalar_X ParticleEnergy::operator()(T_ParticleRef& particle) const
                {
                    detail::KinematicState const state = detail::kinematicStateOf(particle);
                    return KineticEnergy<>()(state.momentum, state.mass);
                }

                template<>
                struct UsesWeighting<ParticleEnergy> : std::true_type
                {
                };
            }
        }
    }
}
