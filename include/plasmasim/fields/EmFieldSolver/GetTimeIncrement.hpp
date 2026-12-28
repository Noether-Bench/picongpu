
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/subcycling/SubcycledSolver_iface.hpp"
#include "plasmasim/param/fieldSolver_param.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_FieldScheme>
            struct GetTimeIncrement
            {
                HOST_DEVICE_INLINE constexpr scalar_X operator()()
                {
                    return sim.scaledUnits.getStepSize();
                }
            };

            template<typename T_WrappedSolver, uint32_t T_numCycles>
            struct GetTimeIncrement<SubCycleSolver<T_WrappedSolver, T_numCycles>>
            {
                HOST_DEVICE_INLINE constexpr scalar_X operator()()
                {
                    return sim.scaledUnits.getStepSize() / static_cast<scalar_X>(T_numCycles);
                }
            };

            HOST_DEVICE_INLINE constexpr scalar_X getTimeIncrement()
            {
                return GetTimeIncrement<FieldUpdater>{}();
            }

        }
    }
}
