
#pragma once

#include "acclib/moduleSystem/Slice.hpp"

#include <vector>

namespace acclib
{
    namespace moduleSystem
    {
        inline bool isStepScheduled(std::vector<moduleSystem::Slice> const& timeSliceList, uint32_t const stepDuration)
        {
            for(auto const& sliceSpec : timeSliceList)
            {
                if(stepDuration >= sliceSpec.values[0] && stepDuration <= sliceSpec.values[1])
                {
                    uint32_t const stepsSinceStart = stepDuration - sliceSpec.values[0];
                    if(stepsSinceStart % sliceSpec.values[2] == 0)
                        return true;
                }
            }
            return false;
        }
    }
}
