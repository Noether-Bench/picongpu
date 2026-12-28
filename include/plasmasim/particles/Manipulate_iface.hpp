
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"

#include <cstdint>
#include <type_traits>

namespace plasmasim
{
    namespace particles
    {

        template<
            typename T_Modifier,
            typename T_ParticleGroup,
            typename T_Predicate = filter::All,
            uint32_t T_region = INNER + OUTER>
        void manipulate(uint32_t const currentStep);

        template<
            typename T_Modifier,
            typename T_ParticleGroup,
            typename T_RegionTilerFactory,
            typename T_Predicate = filter::All>
        void manipulate(uint32_t const currentStep, T_RegionTilerFactory const& regionTilerFactory);


    }
}
