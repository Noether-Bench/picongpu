
#pragma once

#include "plasmasim/particles/mover/switchedPusherPair.hpp"

#include <acclib/traits/InheritsTemplateOf.hpp>

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace mover
        {
            template<typename T_Integrator>
            struct IsPusherComposition : public acclib::traits::InheritsTemplateOf_t<switchedPusherPair::ParticleMover, T_Integrator>
            {
            };

        }
    }
}
