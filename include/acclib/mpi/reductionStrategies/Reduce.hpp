
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/types.hpp"

#include <mpi.h>

namespace acclib
{
    namespace mpi
    {
        namespace reductionStrategies
        {
            struct Reduce
            {
                HOST_INLINE bool isResultReady(int procIndex) const
                {
                    return procIndex == 0;
                }

                template<class Functor, typename Type>
                HOST_INLINE void operator()(
                    Functor,
                    Type* dest,
                    Type* src,
                    size_t const count,
                    MPI_Datatype type,
                    MPI_Op op,
                    MPI_Comm comm) const
                {
                    eventHub::currentTransactionEvent().awaitTaskDone();

                    REQUIRE_MPI_SUCCESS(MPI_Reduce((void*) src, (void*) dest, static_cast<int>(count), type, op, 0, comm));
                }
            };

        }

    }

}
