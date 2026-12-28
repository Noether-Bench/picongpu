
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/communication/IRankCommunicator.hpp"
#include "acclib/eventHub/events/ReceiveNoticeData.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"

#include <memory>

#include <mpi.h>

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class Exchange;

    template<class TYPE, unsigned DIM>
    class MPISendJob : public MPIJob
    {
    public:
        MPISendJob(Exchange<TYPE, DIM>& ex) : MPIJob(), exchange(&ex)
        {
        }

        void init() override
        {
            auto sizeCounterPtr = exchange->getCPtrActiveCount();

            this->request.reset(Environment<DIM>::get().CommunicatorHolder().getCommLink().launchOut(
                exchange->getExchangeDirection(),
                sizeCounterPtr.asBytePtr(),
                sizeCounterPtr.sizeInBytes(),
                exchange->getMsgTag()));
        }

        bool runStep() override
        {
            if(this->hasCompleted())
                return true;

            if(!this->request)
                throw std::runtime_error("request was nullptr (call runStep after freed");

            int flag = 0;
            REQUIRE_MPI_SUCCESS(MPI_Test(this->request.get(), &flag, &(this->status)));

            if(flag)
            {
                this->request.reset();
                this->markDone();
                return true;
            }
            return false;
        }

        ~MPISendJob() override
        {
            notify(this->jobId, SEND_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return std::string("MPISendJob exchange type=") + std::to_string(exchange->getExchangeDirection());
        }

    private:
        Exchange<TYPE, DIM>* exchange;
        std::unique_ptr<MPI_Request> request;
        MPI_Status status;
    };

    template<class TYPE, unsigned DIM>
    class Exchange;

    template<class TYPE, unsigned DIM>
    class MPIReceiveJob : public MPIJob
    {
    public:
        MPIReceiveJob(Exchange<TYPE, DIM>& ex) : MPIJob(), exchange(&ex)
        {
        }

        void init() override
        {
            auto sizeCounterPtr = exchange->getCPtrAllocated();

            this->request.reset(Environment<DIM>::get().CommunicatorHolder().getCommLink().launchIn(
                exchange->getExchangeDirection(),
                sizeCounterPtr.asBytePtr(),
                sizeCounterPtr.sizeInBytes(),
                exchange->getMsgTag()));
        }

        bool runStep() override
        {
            if(this->hasCompleted())
                return true;

            if(!this->request)
                throw std::runtime_error("request was nullptr (call runStep after freed");

            int flag = 0;
            REQUIRE_MPI_SUCCESS(MPI_Test(this->request.get(), &flag, &(this->status)));

            if(flag)
            {
                this->request.reset();
                markDone();
                return true;
            }
            return false;
        }

        ~MPIReceiveJob() override
        {
            int message_bytes;
            REQUIRE_MPI_SUCCESS_NO_EXCEPT(MPI_Get_count(&(this->status), MPI_CHAR, &message_bytes));


            std::unique_ptr<INoticeData> noticeData = std::make_unique<ReceiveNoticeData>(nullptr, message_bytes);

            notify(this->jobId, RECV_DONE, noticeData.get());
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return std::string("MPIReceiveJob exchange type=") + std::to_string(exchange->getExchangeDirection());
        }

    private:
        Exchange<TYPE, DIM>* exchange;
        std::unique_ptr<MPI_Request> request;
        MPI_Status status;
    };

}
