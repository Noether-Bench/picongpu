
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/algorithms/bitReverse.hpp"
#include "acclib/types.hpp"

#include <limits>

namespace acclib
{
    namespace mpi
    {
        template<unsigned T_NUM_DIMS>
        struct RankSeeder
        {
            uint32_t operator()(uint32_t baseSeed)
            {
                auto& gc = acclib::Environment<T_NUM_DIMS>::get().DomainDecomposer();

                uint32_t rank = gc.getRankInWorld();
                uint32_t rankSeed = bitReverse(rank);
                baseSeed = (baseSeed << 16) | (baseSeed >> (sizeof(uint32_t) * CHAR_BIT - 16));
                rankSeed ^= baseSeed;
                return rankSeed;
            }
        };

    }
}
