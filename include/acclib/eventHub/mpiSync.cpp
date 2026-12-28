

#include "acclib/eventHub/mpiSync.hpp"

#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/eventHub/Manager.hpp"

namespace acclib::eventHub
{
    void syncAllRanks(MPI_Comm communicator)
    {
        MPI_Request barrierRequest = MPI_REQUEST_NULL;
        REQUIRE_MPI_SUCCESS(MPI_Ibarrier(communicator, &barrierRequest));
        Manager::sharedInstance().awaitCondition(
            [&]() -> bool
            {
                MPI_Status barrierStatus;
                int flag = 0;
                REQUIRE_MPI_SUCCESS(MPI_Test(&barrierRequest, &flag, &barrierStatus));
                return flag != 0;
            });
    }
}
