
#pragma once

#include "acclib/eventHub/tasks/IJob.hpp"

#include <mpi.h>

namespace acclib
{
    class MPIJob : public IJob
    {
    public:
        MPIJob() : IJob()
        {
            this->setJobKind(IJob::JOB_MPI);
        }

        ~MPIJob() override = default;

    protected:
        inline bool hasCompleted()
        {
            return finished;
        }

        inline void markDone()
        {
            finished = true;
        }

    private:
        bool finished{false};
    };
}
