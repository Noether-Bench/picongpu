
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/events/ReceiveNoticeData.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class Exchange;

    template<class TYPE, unsigned DIM>
    class ReceiveJob : public MPIJob
    {
    public:
        ReceiveJob(Exchange<TYPE, DIM>& ex) : exchange(&ex), state(Constructor)
        {
        }

        void init() override
        {
            state = AwaitReceive;
            if(Environment<>::get().isDeviceDirectComm())
            {
                eventHub::currentTransactionEvent().awaitTaskDone();
            }
            Environment<>::get().Factory().spawnMPIReceiveJob(*exchange, this);
        }

        bool runStep() override
        {
            if(state == Finish)
                return true;

            if(state == AwaitSizeSet)
            {
                if(nullptr == Manager::sharedInstance().lookupTask(sizeTicket.getTargetId()))
                {
                    state = Finish;
                    return true;
                }
                return false;
            }

            if(state != BeginTransfer)
                return false;

            state = AwaitCompletion;
            eventHub::openTransaction();

            if(exchange->hasDeviceStaging())
            {
                if(Environment<>::get().isDeviceDirectComm())
                {
                    exchange->getDeviceStaging().applySize(pendingSize);
                }
                else
                {
                    exchange->getHostStore().applySize(pendingSize);
                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getHostStore(),
                        exchange->getDeviceStaging());
                }

                Environment<>::get().Factory().spawnCopyJob(
                    exchange->getDeviceStaging(),
                    exchange->getDeviceStore(),
                    this);
            }
            else
            {
                if(Environment<>::get().isDeviceDirectComm())
                {
                    exchange->getDeviceStore().applySize(pendingSize);
                    sizeTicket = eventHub::currentTransactionEvent();
                    state = AwaitSizeSet;
                }
                else
                {
                    exchange->getHostStore().applySize(pendingSize);
                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getHostStore(),
                        exchange->getDeviceStore(),
                        this);
                }
            }

            eventHub::closeTransaction();
            return false;
        }

        ~ReceiveJob() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType type, INoticeData* data) override
        {
            switch(type)
            {
            case RECV_DONE:
                if(data != nullptr)
                {
                    auto* receiveInfo = static_cast<ReceiveNoticeData*>(data);
                    pendingSize = receiveInfo->getReceivedBytes() / sizeof(TYPE);
                    state = BeginTransfer;
                    runStep();
                }
                break;
            case COPY:
                state = Finish;
                break;
            default:
                return;
            }
        }

        std::string toString() override
        {
            std::stringstream ss;
            ss << state;
            return std::string("ReceiveJob ") + ss.str();
        }

    private:
        enum phase_t
        {
            Constructor,
            AwaitReceive,
            BeginTransfer,
            AwaitSizeSet,
            AwaitCompletion,
            Finish
        };

        Exchange<TYPE, DIM>* exchange;
        phase_t state;
        size_t pendingSize;
        JobTicket sizeTicket;
    };

}
