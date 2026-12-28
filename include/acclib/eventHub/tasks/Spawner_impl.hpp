
#pragma once

#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/queues/QueueRing.hpp"
#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/eventHub/tasks/CopyJob.hpp"
#include "acclib/eventHub/tasks/SizeTransferJobs.hpp"
#include "acclib/eventHub/tasks/TaskKernel.hpp"
#include "acclib/eventHub/tasks/ReceiveJob.hpp"
#include "acclib/eventHub/tasks/MpiPointToPointJobs.hpp"
#include "acclib/eventHub/tasks/SendJob.hpp"
#include "acclib/eventHub/tasks/FillJob.hpp"
#include "acclib/eventHub/tasks/SignalHandlerTask.hpp"
#include "acclib/memory/buffers/DeviceStore.hpp"
#include "acclib/memory/buffers/Exchange.hpp"
#include "acclib/memory/buffers/HostStore.hpp"

namespace acclib
{
    template<typename T_InBuffer, typename T_OutBuffer>
    inline JobTicket Factory::spawnCopyJob(T_InBuffer& src, T_OutBuffer& dst, IJob* ownerTask)
    {
        auto* task = new CopyJob<T_InBuffer, T_OutBuffer>(src, dst);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnReceiveJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask)
    {
        auto* task = new ReceiveJob<TYPE, DIM>(ex);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnSendJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask)
    {
        auto* task = new SendJob<TYPE, DIM>(ex);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnMPISendJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask)
    {
        auto* task = new MPISendJob<TYPE, DIM>(ex);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnMPIReceiveJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask)
    {
        auto* task = new MPIReceiveJob<TYPE, DIM>(ex);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnFillJob(
        DeviceStore<TYPE, DIM>& dst,
        const TYPE& value,
        IJob* ownerTask)
    {
        auto* task = new FillJob<TYPE, DIM>(dst, value);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnWriteSizeJob(
        DeviceStore<TYPE, DIM>& dst,
        size_t size,
        IJob* ownerTask)
    {
        auto* task = new WriteSizeJob<DeviceStore<TYPE, DIM>>(dst, size);

        return launchJob(*task, ownerTask);
    }

    template<class TYPE, unsigned DIM>
    inline JobTicket Factory::spawnReadSizeJob(
        DeviceStore<TYPE, DIM>& buffer,
        IJob* ownerTask)
    {
        auto* task = new ReadSizeJob<DeviceStore<TYPE, DIM>>(buffer);

        return launchJob(*task, ownerTask);
    }

    inline TaskKernel* Factory::createTaskKernel(std::string taskKernelName, IJob* ownerTask)
    {
        auto* task = new TaskKernel(taskKernelName);

        if(ownerTask != nullptr)
            task->attachSubscriber(ownerTask);

        return task;
    }

    inline JobTicket Factory::launchJob(IJob& task, IJob* ownerTask)
    {
        if(ownerTask != nullptr)
        {
            task.attachSubscriber(ownerTask);
        }
        JobTicket event(task.getJobId());

        task.init();
        Manager::sharedInstance().registerTask(&task);
        eventHub::assignTransactionEvent(event);

        return event;
    }

    template<unsigned T_spaceDim>
    inline JobTicket Factory::spawnStepJob(uint32_t currentStep, auto& checkpointer, bool isOutputStep)
    {
        auto* task = new Signal<T_spaceDim, std::remove_reference_t<decltype(checkpointer)>>(
            currentStep,
            checkpointer,
            isOutputStep);

        JobTicket event(task->getJobId());

        task->init();
        Manager::sharedInstance().registerCooperativeTask(task);
        return event;
    }
}
