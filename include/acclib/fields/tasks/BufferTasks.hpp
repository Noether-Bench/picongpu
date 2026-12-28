
#pragma once

#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/events/ReceiveNoticeData.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/fields/tasks/FieldTaskBuilder.hpp"
#include "acclib/traits/ExchangeCount.hpp"

#include <cstdint>
#include <iostream>

namespace acclib
{
    template<class Field>
    class BufferSendTask : public MPIJob
    {
    public:
        static constexpr uint32_t Dim = Field::dim;

        BufferSendTask(Field& buffer) : m_buffer(buffer), m_state(Constructor)
        {
        }

        void init() override
        {
            m_state = Init;
            JobTicket predecessorEvent = eventHub::currentTransactionEvent();

            for(uint32_t i = 1; i < traits::ExchangeCount<Dim>::value; ++i)
            {
                if(m_buffer.getGridStorage().hasOutLink(i))
                {
                    eventHub::openTransaction(predecessorEvent);
                    FieldTaskBuilder::sharedInstance().scheduleExchangeSend(m_buffer, i);
                    scratchEvent += eventHub::closeTransaction();
                }
            }
            m_state = AwaitSendDone;
        }

        bool runStep() override
        {
            switch(m_state)
            {
            case Init:
                break;
            case AwaitSendDone:
                return nullptr == Manager::sharedInstance().lookupTask(scratchEvent.getTargetId());
            default:
                return false;
            }

            return false;
        }

        ~BufferSendTask() override
        {
            notify(this->jobId, SEND_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "BufferSendTask";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitSendDone
        };

        Field& m_buffer;
        phase_t m_state;
        JobTicket scratchEvent;
    };

    template<class Field>
    class RecvInsertTask : public MPIJob
    {
    public:
        static constexpr uint32_t Dim = Field::dim;

        RecvInsertTask(Field& buffer) : m_buffer(buffer), m_state(Constructor)
        {
        }

        void init() override
        {
            m_state = Init;
            JobTicket predecessorEvent = eventHub::currentTransactionEvent();

            for(uint32_t i = 1; i < traits::ExchangeCount<Dim>::value; ++i)
            {
                if(m_buffer.getGridStorage().hasInLink(i))
                {
                    eventHub::openTransaction(predecessorEvent);
                    FieldTaskBuilder::sharedInstance().scheduleExchangeRecvInsert(m_buffer, i);
                    m_scratchEvent += eventHub::closeTransaction();
                }
            }
            m_state = AwaitReceive;
        }

        bool runStep() override
        {
            switch(m_state)
            {
            case Init:
                break;
            case AwaitReceive:
                if(nullptr == Manager::sharedInstance().lookupTask(m_scratchEvent.getTargetId()))
                {
                    m_state = Insert;
                }
                break;
            case Insert:
                m_state = Wait;
                eventHub::openTransaction();
                for(uint32_t i = 1; i < traits::ExchangeCount<Dim>::value; ++i)
                {
                    if(m_buffer.getGridStorage().hasInLink(i))
                    {
                        m_buffer.accumulateIntoBorder(i);
                    }
                }
                m_scratchEvent = eventHub::closeTransaction();
                m_state = AwaitInsertDone;
                break;
            case Wait:
                break;
            case AwaitInsertDone:
                if(nullptr == Manager::sharedInstance().lookupTask(m_scratchEvent.getTargetId()))
                {
                    m_state = Finish;
                    return true;
                }
                break;
            case Finish:
                return true;
            default:
                return false;
            }

            return false;
        }

        ~RecvInsertTask() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "RecvInsertTask";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            Wait,
            Insert,
            AwaitInsertDone,
            AwaitReceive,
            Finish
        };

        Field& m_buffer;
        phase_t m_state;
        JobTicket m_scratchEvent;
    };

}
