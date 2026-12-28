

#pragma once

#include "acclib/Environment.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/eventHub/tasks/MPIJob.hpp"
#include "acclib/traits/ExchangeCount.hpp"

namespace acclib
{
    template<class T_SpeciesContainer>
    class TaskPullParticles : public MPIJob
    {
    public:
        using SpeciesBuffer = T_SpeciesContainer;
        using GuardPolicySet = typename SpeciesBuffer::GuardPolicySet;
        using MigratingPolicy = typename GuardPolicySet::MigratingPolicy;
        using NonMigratingPolicy = typename GuardPolicySet::NonMigratingPolicy;

        static constexpr uint32_t dim = SpeciesBuffer::dim;

        TaskPullParticles(SpeciesBuffer& ptclBase) : ptclBase(ptclBase), state(Constructor)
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

                if(ptclBase.getPtclBuffer().hasInLink(i))
                    recvPolicyWithData.acceptIncoming(ptclBase, i);
                else
                    recvPolicyNoData.acceptIncoming(ptclBase, i);

                scratchEvent += eventHub::closeTransaction();
            }

            state = AwaitReceive;
        }

        bool runStep() override
        {
            switch(state)
            {
            case Init:
                break;
            case AwaitReceive:
                if(nullptr == Manager::sharedInstance().lookupTask(scratchEvent.getTargetId()))
                    state = RequestGapFill;
                break;
            case RequestGapFill:
                state = AwaitGapFill;
                eventHub::openTransaction();
                ptclBase.compactBorderHoles();
                scratchEvent = eventHub::closeTransaction();
                state = Finish;
                break;
            case AwaitGapFill:
                break;
            case Finish:
                return nullptr == Manager::sharedInstance().lookupTask(scratchEvent.getTargetId());
            default:
                return false;
            }

            return false;
        }

        ~TaskPullParticles() override
        {
            notify(this->jobId, RECV_DONE, nullptr);
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return "TaskPullParticles";
        }

    private:
        enum phase_t
        {
            Constructor,
            Init,
            AwaitReceive,
            RequestGapFill,
            AwaitGapFill,
            Finish
        };

        SpeciesBuffer& ptclBase;
        phase_t state;
        JobTicket scratchEvent;
    };

}
