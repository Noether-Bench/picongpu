
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/AbsorberBase.hpp"

#include <acclib/Environment.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace none
            {
                class NoAbsorberImpl : public AbsorberBase
                {
                public:
                    NoAbsorberImpl(TilingDesc const cellSetup) : AbsorberBase(FieldEdgeDamping::Kind::None, cellSetup)
                    {
                        NdVector<AXES3> const periodicAxes
                            = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();
                        auto allAxesPeriodic = true;
                        for(uint32_t axis = 0u; axis < spatialDims; axis++)
                            if(!periodicAxes[axis])
                                allAxesPeriodic = false;
                        if(!allAxesPeriodic)
                            throw std::runtime_error(
                                "None sponge implementation instantiated, but some boundaries are not periodicFlags");
                    }
                };

            }
        }
    }
}
