
#pragma once

#include "acclib/types.hpp"

#include <mpi.h>

namespace acclib
{
    namespace mpi
    {
        struct MPI_RepeatedDatatype
        {
            MPI_RepeatedDatatype(MPI_Datatype type, uint32_t factor) : dataType(type), repeatCount(factor)
            {
            }

            MPI_Datatype dataType;
            uint32_t repeatCount;
        };
    }
}
