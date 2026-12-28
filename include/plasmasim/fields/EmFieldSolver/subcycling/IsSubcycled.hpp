
#pragma once

#include "plasmasim/fields/EmFieldSolver/subcycling/SubcycledSolver_iface.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace traits
            {
                template<typename T_FieldScheme>
                struct IsSubCycle : std::false_type
                {
                };

                template<typename T_WrappedSolver, uint32_t T_numCycles>
                struct IsSubCycle<SubCycleSolver<T_WrappedSolver, T_numCycles>> : std::true_type
                {
                };
            }
        }
    }
}
