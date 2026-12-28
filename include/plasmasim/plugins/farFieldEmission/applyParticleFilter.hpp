
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/radiation_param.hpp"
#include "plasmasim/particles/Manipulate.hpp"

#include <acclib/traits/TagPresence.hpp>

namespace plasmasim::plugins::farFieldEmission
{
    template<typename T_ParticleGroup>
    inline void applyParticleFilter(
        [[maybe_unused]] std::shared_ptr<T_ParticleGroup>& species,
        [[maybe_unused]] uint32_t const currentStep)
    {
        constexpr bool hasEmissionFilter
            = acclib::traits::TagPresence<typename T_ParticleGroup::PageType, emissionMask>::type::value;

        if constexpr(hasEmissionFilter)
        {
            auto applyFilter
                = particles::manipulate<plasmasim::plugins::farFieldEmission::EmissionParticleFilter, T_ParticleGroup>(currentStep);
        }
    }
}
