
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/transitionRadiation_param.hpp"
#include "plasmasim/particles/Manipulate.hpp"
#include "plasmasim/plugins/transitionEmission/TransitionMask.hpp"

#include <acclib/traits/TagPresence.hpp>

#include <memory>

namespace plasmasim::plugins::transitionEmission
{
    template<typename T_ParticleGroup>
    inline void applyParticleFilter(std::shared_ptr<T_ParticleGroup>& species, uint32_t const currentStep)
    {
        constexpr bool hasFoilRadiationFilter
            = acclib::traits::TagPresence<typename T_ParticleGroup::PageType, transitionEmissionMask>::type::value;

        if constexpr(hasFoilRadiationFilter)
            particles::manipulate<plasmasim::plugins::transitionEmission::LorentzCutoffFilter, T_ParticleGroup>(currentStep);
    }
}
