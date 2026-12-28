
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace workerTeam
    {
        template<uint32_t T_itemCount, uint32_t T_workerCount, uint32_t T_vectorWidth>
        struct Config
        {
            static constexpr uint32_t itemCount = T_itemCount;
            static constexpr uint32_t numWorkers = T_workerCount;
            static constexpr uint32_t vectorWidth = T_vectorWidth;

            static constexpr uint32_t maxItemsPerWorker
                = ((itemCount + vectorWidth * numWorkers - 1u) / (vectorWidth * numWorkers)) * vectorWidth;
        };
    }
}
