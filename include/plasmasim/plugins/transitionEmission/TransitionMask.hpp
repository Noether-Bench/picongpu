
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            template<bool hasTransitionEmissionMask>
            struct GetTransitionEmissionMask
            {
                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE bool operator()(T_ParticleRef const& particle) const
                {
                    return particle[transitionEmissionMask_];
                }
            };

            template<>
            struct GetTransitionEmissionMask<false>
            {
                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE bool operator()(T_ParticleRef const&) const
                {
                    return true;
                }
            };

            template<typename T_ParticleRef>
            HOST_DEVICE_INLINE bool getTransitionEmissionMask(T_ParticleRef const& particle)
            {
                constexpr bool hasTransitionEmissionMask = acclib::traits::
                    TagPresence<typename T_ParticleRef::PageType, transitionEmissionMask>::type::value;
                return GetTransitionEmissionMask<hasTransitionEmissionMask>{}(particle);
            }

        }
    }
}
