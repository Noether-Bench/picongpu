
#pragma once

#include "plasmasim/particles/binaryScatter/collision_iface.hpp"

#include <algorithm>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace precision
            {
                using float_CLSN = scalar_64;
            }

            constexpr bool printScreeningRadius = false;

            using ScreeningSpeciesSeq = MakeList_t<>;
            using ColliderList = acclib::mp_list<>;

            constexpr uint32_t cellListBatchSize = std::min(NOMINAL_PARTICLES_PER_VOXEL, 4u);

        }
    }
}
