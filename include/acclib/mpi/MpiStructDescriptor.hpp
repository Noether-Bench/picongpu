
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/mpi/MPI_RepeatedDatatype.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace mpi
    {
        namespace def
        {
            template<typename Type>
            struct MpiStructDescriptor;

        }

        template<typename Type>
        HOST_INLINE acclib::mpi::MPI_RepeatedDatatype getMPI_RepeatedDatatype()
        {
            return def::MpiStructDescriptor<Type>()();
        }

    }

}

#include "acclib/mpi/GetMPI_RepeatedDatatype_impl.hpp"
