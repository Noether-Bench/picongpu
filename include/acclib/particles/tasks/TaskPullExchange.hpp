

#pragma once

#include "acclib/Environment.hpp"
#include "acclib/assert.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/traits/ExchangeCount.hpp"

namespace acclib
{
    template<class PtclBase>
    class TaskPullExchange : public MPIJob
    {
    public:
        TaskPullExchange(PtclBase& ptclBase, uint32_t exchange)
            : ptclBase(ptclBase)
            , state(Constructor)
            , priorEvent(eventHub::currentTransactionEvent())
            , exchange(exchange)
            , maxSize(ptclBase.getPtclBuffer().getIncomingStack(exchange).getParticleCapacity())
            , lastFillLevel(0)
        {
        }

        void init() override
        {
            state = Init;
            lastPullEvent = ptclBase.getPtclBuffer().asyncRecvBorderPages(priorEvent, exchange);
            priorEvent = lastPullEvent;
            state = AwaitRecvData;
        }

        bool runStep() override
        {
            switch(state)
            {
            case Init:
                break;
            case AwaitRecvData:

                if(nullptr != Manager::sharedInstance().lookupTask(lastPullEvent.getTargetId()))
                    break;

                state = StartInsert;
                eventHub::openTransaction();
                lastFillLevel
                    = ptclBase.getPtclBuffer().getIncomingStack(exchange).getHostParticleCount();
                ptclBase.insertIncomingPtcls(exchange);
                scratchEvent = eventHub::closeTransaction();
                priorEvent = scratchEvent;
                state = AwaitInsert;
                break;
            case StartInsert:
                break;
            case AwaitInsert:
                if(nullptr != Manager::sharedInstance().lookupTask(scratchEvent.getTargetId()))
                    break;

                state = Wait;
                ACCLIB_ASSERT(lastFillLevel <= maxSize);
                if(lastFillLevel == maxSize)
                    init();
                else
                {
                    state = Finished;
                    return true;
                }
                break;
            case Wait:
                break;
            case Finished:
                return true;
            default:
                return false;
            }

            return false;
        }

        ~TaskPullExchange() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "TaskPullExchange";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitRecvData,
            StartInsert,
            AwaitInsert,
            Wait,
            Finished
        };

        PtclBase& ptclBase;
        phase_t state;
        JobTicket scratchEvent;
        JobTicket lastPullEvent;
        JobTicket priorEvent;
        uint32_t exchange;
        size_t maxSize;
        size_t lastFillLevel;
    };

}
