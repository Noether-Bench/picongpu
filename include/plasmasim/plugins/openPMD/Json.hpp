
#pragma once

#include <string>

#include <mpi.h>

namespace plasmasim::openPMD
{
    auto mergeJsonConfig(std::string const& cliJsonInput, MPI_Comm) -> std::string;
}
