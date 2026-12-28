

#pragma once

#include <mpi.h>

namespace acclib::eventHub
{
    void syncAllRanks(MPI_Comm communicator);
}
