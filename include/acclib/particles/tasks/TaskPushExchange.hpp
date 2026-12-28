

#pragma once

#include "acclib/Environment.hpp"
#include "acclib/assert.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/type/Exchange.hpp"

namespace acclib
{
    template<class PtclBase>
    class TaskPushExchange : public MPIJob
    {
    public:
        TaskPushExchange(PtclBase& ptclBase, uint32_t exchange)
            : ptclBase(ptclBase)
            , state(Constructor)
            , lastPushEvent(JobTicket())
            , priorEvent(eventHub::currentTransactionEvent())
            , exchange(exchange)
            , maxSize(ptclBase.getPtclBuffer().getOutgoingStack(exchange).getParticleCapacity())
            , lastFillLevel(0)
            , retryAttempts(0)
        {
        }

        void init() override
        {
            state = Init;
            eventHub::openTransaction(priorEvent);
            ptclBase.stageGuardOutgoing(exchange);
            scratchEvent = eventHub::closeTransaction();
            state = AwaitBashDone;
        }

        bool runStep() override
        {
            if(state == AwaitBashDone)
            {
                if(nullptr == Manager::sharedInstance().lookupTask(scratchEvent.getTargetId())
                   && nullptr == Manager::sharedInstance().lookupTask(lastPushEvent.getTargetId()))
                {
                    state = StartSend;
                    eventHub::openTransaction();
                    lastFillLevel
                        = ptclBase.getPtclBuffer().getOutgoingStack(exchange).getDeviceParticleCount();
                    lastPushEvent = ptclBase.getPtclBuffer().asyncSendBorderPages(
                        eventHub::currentTransactionEvent(),
                        exchange);
                    priorEvent = lastPushEvent;
                    eventHub::closeTransaction();
                    state = AwaitSendDone;
                }
            }
            else if(state == AwaitSendDone)
            {
                if(nullptr == Manager::sharedInstance().lookupTask(scratchEvent.getTargetId()))
                {
                    ACCLIB_ASSERT(lastFillLevel <= maxSize);
                    if(lastFillLevel == maxSize)
                    {
                        ++retryAttempts;
                        init();
                    }
                    else
                        state = AwaitSendEnd;
                }
            }
            else if(state == AwaitSendEnd)
            {
                if(nullptr == Manager::sharedInstance().lookupTask(lastPushEvent.getTargetId()))
                {
                    state = Finished;
                    return true;
                }
            }
            else if(state == Finished)
                return true;

            return false;
        }

        ~TaskPushExchange() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
            if(retryAttempts != 0)
            {
                std::cerr << "Performance warning: send/receive buffer for species " << PtclBase::PageType::getName()
                          << " is too small (max: " << maxSize << ", direction: " << exchange << " '"
                          << NeighborSideNames{}[exchange] << "'"
                          << ", retries: " << retryAttempts << "). To remove this warning consider increasing "
                          << "BYTES_EXCHANGE_{X,Y,Z} in memory_param.hpp" << std::endl;
            }
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "TaskPushExchange";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitBashDone,
            StartSend,
            AwaitSendDone,
            AwaitSendEnd,
            Finished
        };

        PtclBase& ptclBase;
        phase_t state;
        JobTicket scratchEvent;
        JobTicket lastPushEvent;
        JobTicket priorEvent;
        uint32_t exchange;
        size_t maxSize;
        size_t lastFillLevel;
        size_t retryAttempts;
    };

}
