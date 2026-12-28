
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class Exchange;

    template<class TYPE, unsigned DIM>
    class SendJob : public MPIJob
    {
    public:
        SendJob(Exchange<TYPE, DIM>& ex) : exchange(&ex), state(Constructor)
        {
        }

        void init() override
        {
            state = Prepared;
            if(exchange->hasDeviceStaging())
            {
                if(Environment<>::get().isDeviceDirectComm())
                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getDeviceStore(),
                        exchange->getDeviceStaging(),
                        this);
                else
                {
                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getDeviceStore(),
                        exchange->getDeviceStaging());

                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getDeviceStaging(),
                        exchange->getHostStore(),
                        this);
                }
            }
            else
            {
                if(Environment<>::get().isDeviceDirectComm())
                {
                    eventHub::currentTransactionEvent().awaitTaskDone();
                    state = ReadyToSend;
                }
                else
                    Environment<>::get().Factory().spawnCopyJob(
                        exchange->getDeviceStore(),
                        exchange->getHostStore(),
                        this);
            }
        }

        bool runStep() override
        {
            switch(state)
            {
            case Prepared:
                break;
            case ReadyToSend:
                state = Sent;
                eventHub::openTransaction();
                Environment<>::get().Factory().spawnMPISendJob(*exchange, this);
                eventHub::closeTransaction();
                break;
            case Sent:
                break;
            case Finish:
                return true;
            default:
                return false;
            }

            return false;
        }

        ~SendJob() override
        {
            notify(this->jobId, SEND_DONE, nullptr);
        }

        void event(id_t, EventType type, INoticeData*) override
        {
            if(type == COPY)
            {
                state = ReadyToSend;
                runStep();
            }

            if(type == SEND_DONE)
            {
                state = Finish;
            }
        }

        std::string toString() override
        {
            std::stringstream ss;
            ss << state;
            return std::string("SendJob ") + ss.str();
        }

    private:
        enum phase_t
        {
            Constructor,
            Prepared,
            ReadyToSend,
            Sent,
            Finish
        };

        Exchange<TYPE, DIM>* exchange;
        phase_t state;
    };

}
