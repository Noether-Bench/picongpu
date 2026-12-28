

#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            using ParticleFilterSet = MakeList_t<All>;

        }

        namespace traits
        {
        }
    }
}
