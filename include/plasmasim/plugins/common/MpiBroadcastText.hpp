
#pragma once

#include <string>
#include <vector>

#include <mpi.h>

namespace plasmasim
{
    template<typename>
    struct MPI_DatatypeOf;

    template<>
    struct MPI_DatatypeOf<unsigned long>
    {
        MPI_Datatype value = MPI_UNSIGNED_LONG;
    };

    template<>
    struct MPI_DatatypeOf<unsigned long long>
    {
        MPI_Datatype value = MPI_UNSIGNED_LONG_LONG;
    };

    template<>
    struct MPI_DatatypeOf<unsigned>
    {
        MPI_Datatype value = MPI_UNSIGNED;
    };

    std::string collective_file_read(std::string const& path, MPI_Comm comm);
}
