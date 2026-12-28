
#pragma once

#include "acclib/assert.hpp"
#include "acclib/eventHub/events/NoticeHub.hpp"
#include "acclib/eventHub/events/INoticeObserver.hpp"
#include "acclib/types.hpp"

#include <set>
#include <string>

namespace acclib
{
    class IJob
        : public NoticeHub
        , public INoticeObserver
    {
    public:
        enum TaskType
        {
            TASK_UNSPECIFIED,
            TASK_ACCELERATOR,
            JOB_MPI,
            TASK_CPU
        };

        IJob()
        {
            static id_t nextJobId = 1;

            jobId = nextJobId++;
            ACCLIB_ASSERT(jobId > 0);
        }

        ~IJob() override = default;

        bool execute()
        {
            return runStep();
        }

        virtual void init() = 0;

        id_t getJobId() const
        {
            return jobId;
        }

        virtual IJob::TaskType getJobKind()
        {
            return storedType;
        }

        void setJobKind(IJob::TaskType nextTaskType)
        {
            storedType = nextTaskType;
        }

        virtual std::string toString() = 0;

    protected:
        virtual bool runStep() = 0;

        id_t jobId;
        TaskType storedType{IJob::TASK_UNSPECIFIED};
    };

}
