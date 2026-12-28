

#pragma once

#include "acclib/eventHub/tasks/DeviceJob.hpp"

namespace acclib
{
    class TaskKernel : public DeviceJob
    {
    public:
        TaskKernel(std::string kernelName) : DeviceJob(), checksArmed(false), kernelName(kernelName)
        {
        }

        ~TaskKernel() override
        {
            notify(this->jobId, KERNEL, nullptr);
        }

        bool runStep() override
        {
            if(checksArmed)
            {
                return hasCompleted();
            }
            return false;
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        void armChecks();

        std::string toString() override
        {
            return std::string("TaskKernel ") + kernelName;
        }

        void init() override
        {
        }

    private:
        bool checksArmed;
        std::string kernelName;
    };

}
