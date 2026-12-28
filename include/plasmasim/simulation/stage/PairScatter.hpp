
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/DeviceMemoryPool.hpp"

#include <utility>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class PairScatter
            {
            public:
                PairScatter(std::shared_ptr<DeviceMemoryPool>& heap) : m_heap(heap)
                {
                }

                void operator()(TilingDesc const cellSetup, uint32_t const currentStep) const;

            private:
                std::shared_ptr<DeviceMemoryPool> m_heap;
            };
        }
    }
}
