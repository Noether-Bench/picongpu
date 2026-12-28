
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/traits/ExchangeCount.hpp"

namespace acclib
{
    template<class T_SpeciesContainer>
    class TaskPushParticles : public MPIJob
    {
    public:
        using SpeciesBuffer = T_SpeciesContainer;
        using GuardPolicySet = typename SpeciesBuffer::GuardPolicySet;
        using MigratingPolicy = typename GuardPolicySet::MigratingPolicy;
        using NonMigratingPolicy = typename GuardPolicySet::NonMigratingPolicy;

        static constexpr uint32_t dim = SpeciesBuffer::dim;

        TaskPushParticles(SpeciesBuffer& ptclBase) : ptclBase(ptclBase), state(Constructor)
        {
        }

        void init() override
        {
            state = Init;
            JobTicket predecessorEvent = eventHub::currentTransactionEvent();
            MigratingPolicy recvPolicyWithData;
            NonMigratingPolicy recvPolicyNoData;

            static constexpr int32_t exchangeCount = traits::ExchangeCount<dim>::value;
            for(int i = 1; i < exchangeCount; ++i)
            {
                eventHub::openTransaction(predecessorEvent);

                if(ptclBase.getPtclBuffer().hasOutLink(i))
                    recvPolicyWithData.dispatchOutgoing(ptclBase, i);
                else
                    recvPolicyNoData.dispatchOutgoing(ptclBase, i);

                scratchEvent += eventHub::closeTransaction();
            }

            state = AwaitSendDone;
        }

        bool runStep() override
        {
            switch(state)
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

        ~TaskPushParticles() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "TaskPushParticles";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitSendDone
        };

        SpeciesBuffer& ptclBase;
        phase_t state;
        JobTicket scratchEvent;
    };

}
