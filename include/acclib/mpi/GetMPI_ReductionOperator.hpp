
#pragma once

#include "acclib/types.hpp"

#include <mpi.h>

namespace acclib
{
    namespace mpi
    {
        template<class Functor>
        MPI_Op getMpiReduceOp();
    }
}
