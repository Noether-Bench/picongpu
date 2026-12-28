
#pragma once


#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/events/ReceiveNoticeData.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/fields/tasks/FieldTaskBuilder.hpp"

namespace acclib
{
    template<class Field>
    class ExchangeSendTask : public MPIJob
    {
    public:
        ExchangeSendTask(Field& buffer, uint32_t exchange)
            : m_buffer(buffer)
            , m_state(Constructor)
            , m_priorEvent(eventHub::currentTransactionEvent())
            , m_exchangeIdx(exchange)
        {
        }

        void init() override
        {
            m_state = Init;
            eventHub::openTransaction(m_priorEvent);
            m_buffer.copyGhostToExchange(m_exchangeIdx);
            m_priorEvent = eventHub::closeTransaction();
            m_state = AwaitBashDone;
        }

        bool runStep() override
        {
            switch(m_state)
            {
            case Finished:
                return true;
            case AwaitBashDone:
                if(nullptr == Manager::sharedInstance().lookupTask(m_priorEvent.getTargetId()))
                {
                    m_state = StartSend;
                    m_sendDoneEvent = m_buffer.getGridStorage().chainOut(JobTicket(), m_exchangeIdx);
                    m_priorEvent = m_sendDoneEvent;
                    m_state = AwaitSendEnd;
                }
                break;
            case AwaitSendEnd:
                if(nullptr == Manager::sharedInstance().lookupTask(m_sendDoneEvent.getTargetId()))
                {
                    m_state = Finished;
                    return true;
                }
                break;
            default:
                break;
            }

            return false;
        }

        ~ExchangeSendTask() override
        {
            notify(this->jobId, SEND_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "ExchangeSendTask";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitBashDone,
            StartSend,
            AwaitSendEnd,
            Finished
        };

        Field& m_buffer;
        phase_t m_state;
        JobTicket m_sendDoneEvent;
        JobTicket m_priorEvent;
        uint32_t m_exchangeIdx;
    };

    template<class Field>
    class ExchangeRecvInsertTask : public MPIJob
    {
    public:
        ExchangeRecvInsertTask(Field& buffer, uint32_t exchange)
            : m_buffer(buffer)
            , m_state(Constructor)
            , priorEvent(eventHub::currentTransactionEvent())
            , m_exchangeIdx(exchange)
        {
        }

        void init() override
        {
            m_state = Init;
            priorEvent = m_buffer.getGridStorage().chainIn(priorEvent, m_exchangeIdx);
            m_state = AwaitRecvData;
        }

        bool runStep() override
        {
            switch(m_state)
            {
            case Init:
                break;
            case AwaitRecvData:
                if(nullptr == Manager::sharedInstance().lookupTask(priorEvent.getTargetId()))
                {
                    m_state = Finished;
                    return true;
                }
                break;
            case Finished:
                return true;
            default:
                return false;
            }

            return false;
        }

        ~ExchangeRecvInsertTask() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            std::ostringstream stateText;
            stateText << m_state;
            return std::string("ExchangeRecvInsertTask/") + stateText.str();
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitRecvData,
            Finished
        };

        Field& m_buffer;
        phase_t m_state;
        JobTicket mergeEvent;
        JobTicket priorEvent;
        uint32_t m_exchangeIdx;
    };

}
