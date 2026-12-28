
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    namespace particles
    {
        namespace policies
        {
            struct ShareParticles
            {
                template<class T_SpeciesContainer>
                void dispatchOutgoing(T_SpeciesContainer& par, int32_t direction) const
                {
                    Environment<>::get().ParticleTaskMaker().createTaskPushExchange(par, direction);
                }

                template<class T_SpeciesContainer>
                void acceptIncoming(T_SpeciesContainer& par, int32_t direction) const
                {
                    Environment<>::get().ParticleTaskMaker().createTaskPullExchange(par, direction);
                }
            };

        }
    }

    namespace particles
    {
        namespace policies
        {
            struct PurgeParticles
            {
                template<class T_SpeciesContainer>
                void dispatchOutgoing(T_SpeciesContainer& par, int32_t direction) const
                {
                    par.purgeGuardPtcls(direction);
                }

                template<class T_SpeciesContainer>
                void acceptIncoming(T_SpeciesContainer& par, int32_t direction) const
                {
                }
            };

        }
    }

    namespace particles
    {
        namespace policies
        {
            struct SkipParticles
            {
                template<typename T_SpeciesContainer>
                void dispatchOutgoing(T_SpeciesContainer& par, int32_t direction) const
                {
                }

                template<typename T_SpeciesContainer>
                void acceptIncoming(T_SpeciesContainer& par, int32_t direction) const
                {
                }
            };

        }
    }
}
