
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/eventHub/events/JobTicket.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/eventHub/tasks/TaskKernel.hpp"
#include "acclib/types.hpp"

#include <string>

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class HostStore;

    template<class TYPE, unsigned DIM>
    class DeviceStore;

    template<class TYPE, unsigned DIM>
    class Exchange;

    class Factory
    {
    public:
        template<typename T_InBuffer, typename T_OutBuffer>
        JobTicket spawnCopyJob(T_InBuffer& src, T_OutBuffer& dst, IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnReceiveJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnSendJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnMPISendJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnMPIReceiveJob(Exchange<TYPE, DIM>& ex, IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnFillJob(
            DeviceStore<TYPE, DIM>& dst,
            const TYPE& value,
            IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnWriteSizeJob(
            DeviceStore<TYPE, DIM>& dst,
            size_t size,
            IJob* ownerTask = nullptr);

        template<class TYPE, unsigned DIM>
        JobTicket spawnReadSizeJob(
            DeviceStore<TYPE, DIM>& buffer,
            IJob* ownerTask = nullptr);

        TaskKernel* createTaskKernel(std::string taskKernelName, IJob* ownerTask = nullptr);

        JobTicket launchJob(IJob& task, IJob* ownerTask);

        template<unsigned T_spaceDim>
        JobTicket spawnStepJob(uint32_t currentStep, auto& checkpointer, bool isOutputStep);

    private:
        friend struct detail::Environment;

        Factory() = default;

        Factory(Factory const&) = default;

        static Factory& sharedInstance()
        {
            static Factory instance;
            return instance;
        }
    };

}
