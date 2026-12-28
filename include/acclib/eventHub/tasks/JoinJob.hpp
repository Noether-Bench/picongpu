

#pragma once


#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/DeviceJob.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"

namespace acclib
{
    class JoinJob : public DeviceJob
    {
    public:
        JoinJob(IJob& s1, IJob& s2) : DeviceJob(), firstJobId(s1.getJobId()), secondJobId(s2.getJobId())
        {
            combine(s1, s2);
        }

        ~JoinJob() override
        {
            notify(this->jobId, BOOL_AND, nullptr);
        }

        void init() override
        {
        }

        bool runStep() override
        {
            return (firstJobId == 0) && (secondJobId == 0);
        }

        void event(id_t passiveTaskKey, EventType, INoticeData*) override
        {
            if(firstJobId == passiveTaskKey)
            {
                firstJobId = 0;
                followPendingJob(secondJobId);
            }
            else if(secondJobId == passiveTaskKey)
            {
                secondJobId = 0;
                followPendingJob(firstJobId);
            }
            else
                std::runtime_error("task id not known");

            if(runStep())
            {
                delete this;
            }
        }

        std::string toString() override
        {
            return std::string("JoinJob (") + JobTicket(firstJobId).toString() + std::string(" - ")
                   + JobTicket(secondJobId).toString() + std::string(" )");
        }

    private:
        void followPendingJob(id_t pendingJobId)
        {
            IJob* task = Manager::sharedInstance().lookupTask(pendingJobId);
            if(task != nullptr)
            {
                IJob::TaskType type = task->getJobKind();
                if(type == IJob::TASK_ACCELERATOR)
                {
                    this->stream = static_cast<DeviceJob*>(task)->computeQueueFor();
                    this->setJobKind(IJob::TASK_ACCELERATOR);
                    this->m_fenceHandle = static_cast<DeviceJob*>(task)->getFenceHandle();
                    this->hasFenceHandle = true;
                }
            }
        }

        inline void combine(IJob& s1, IJob& s2)
        {
            s1.attachSubscriber(this);
            s2.attachSubscriber(this);
            if(s1.getJobKind() == IJob::TASK_ACCELERATOR && s2.getJobKind() == IJob::TASK_ACCELERATOR)
            {
                this->setJobKind(IJob::TASK_ACCELERATOR);
                this->attachQueue(static_cast<DeviceJob&>(s2).computeQueueFor());
                if(static_cast<DeviceJob&>(s1).computeQueueFor()
                   != static_cast<DeviceJob&>(s2).computeQueueFor())
                    this->computeQueueFor()->awaitFence(static_cast<DeviceJob&>(s1).getFenceHandle());
                this->activate();
            }
            else if(s1.getJobKind() == IJob::JOB_MPI && s2.getJobKind() == IJob::TASK_ACCELERATOR)
            {
                this->setJobKind(IJob::JOB_MPI);
            }
            else if(s2.getJobKind() == IJob::JOB_MPI && s1.getJobKind() == IJob::TASK_ACCELERATOR)
            {
                this->setJobKind(IJob::JOB_MPI);
            }
            else if(s1.getJobKind() == IJob::JOB_MPI && s2.getJobKind() == IJob::JOB_MPI)
            {
                this->setJobKind(IJob::JOB_MPI);
            }
        }

        id_t firstJobId;
        id_t secondJobId;
    };

}
