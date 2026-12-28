
#pragma once

#include "plasmasim/traits/CurlTrait.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_WrappedSolver, uint32_t T_numCycles>
            class SubCycleSolver;

        }
    }

    namespace traits
    {
        template<typename T_WrappedSolver, uint32_t T_numCycles>
        struct GetECurlOp<fields::emSchemes::SubCycleSolver<T_WrappedSolver, T_numCycles>>
            : public GetECurlOp<T_WrappedSolver>
        {
        };

        template<typename T_WrappedSolver, uint32_t T_numCycles>
        struct GetBCurlOp<fields::emSchemes::SubCycleSolver<T_WrappedSolver, T_numCycles>>
            : public GetBCurlOp<T_WrappedSolver>
        {
        };
    }
}
