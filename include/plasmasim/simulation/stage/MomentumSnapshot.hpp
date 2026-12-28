
#pragma once

#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/particles/traits/SpeciesByIdentifier.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct MomentumSnapshot
            {
                void operator()(uint32_t const step) const
                {
                    using acclib::particles::traits::SpeciesByIdentifier;
                    using SpeciesWithMomentumSnapshot =
                        typename SpeciesByIdentifier<AllSpeciesList, momentumPrevious>::type;
                    using MomentumSnapshotCopy = particles::manipulators::singlePtcl::CloneAttribute<momentumPrevious, momentum>;
                    particles::manipulate<MomentumSnapshotCopy, SpeciesWithMomentumSnapshot>(step);
                }
            };

        }
    }
}
