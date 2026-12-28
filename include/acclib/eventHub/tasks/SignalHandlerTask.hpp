
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/runControl/signal.hpp"

#include <mpi.h>

namespace acclib
{
    template<unsigned T_spaceDim, typename T_CheckpointManager>
    class Signal final : public IJob
    {
    public:
        Signal(uint32_t currentStep, T_CheckpointManager& checkpointer, bool isOutputStep)
            : m_checkpointManager(checkpointer)
            , m_verboseLogging(isOutputStep)
        {
            if(signal::received())
            {
                m_stepSync.requested = currentStep + 1;
                m_state = Init;

                if(m_verboseLogging)
                    std::cout << "RAISE: received." << std::endl;
            }
        }

        void init() override
        {
            if(m_state == Init)
            {
                REQUIRE_MPI_SUCCESS(MPI_Iallreduce(
                    &m_stepSync.requested,
                    &m_stepSync.agreed,
                    1,
                    MPI_UINT32_T,
                    MPI_MAX,
                    Environment<T_spaceDim>::get().DomainDecomposer().getCommLink().getSignalComm(),
                    &m_stepSync.request));


                m_signalSync.localFlags[checkpointRequested] = signal::wantsCheckpoint();
                m_signalSync.localFlags[wantsStop] = signal::wantsStop();

                REQUIRE_MPI_SUCCESS(MPI_Iallreduce(
                    m_signalSync.localFlags.data(),
                    m_signalSync.reducedCounts.data(),
                    m_signalSync.reducedCounts.size(),
                    MPI_UINT32_T,
                    MPI_SUM,
                    Environment<T_spaceDim>::get().DomainDecomposer().getCommLink().getSignalComm(),
                    &m_signalSync.request));

                m_state = AwaitMpiReduction;
            }
        }

        bool runStep() override
        {
            if(m_state == Finished)
                return true;

            if(m_state == AwaitMpiReduction)
            {
                if(m_stepSync.request != MPI_REQUEST_NULL)
                {
                    MPI_Status stepTestStatus;

                    int flag = 0;
                    REQUIRE_MPI_SUCCESS(MPI_Test(&m_stepSync.request, &flag, &stepTestStatus));
                    if(flag != 0)
                        m_stepSync.request = MPI_REQUEST_NULL;
                }
                else if(m_signalSync.request != MPI_REQUEST_NULL)
                {
                    MPI_Status signalTestStatus;

                    int flag = 0;
                    REQUIRE_MPI_SUCCESS(MPI_Test(&m_signalSync.request, &flag, &signalTestStatus));
                    if(flag != 0)
                        m_signalSync.request = MPI_REQUEST_NULL;
                }
                if(m_stepSync.request == MPI_REQUEST_NULL && m_signalSync.request == MPI_REQUEST_NULL)
                    m_state = ProcessSignals;
            }

            if(m_state != ProcessSignals)
                return false;

            uint32_t mpiRankCount = Environment<T_spaceDim>::get().DomainDecomposer().getCommLink().getSize();
            bool checkpointDue = m_signalSync.reducedCounts[checkpointRequested] == mpiRankCount;
            bool haltAllRanks = m_signalSync.reducedCounts[wantsStop] == mpiRankCount;

            if(checkpointDue)
            {
                if(m_verboseLogging)
                    std::cout << "RAISE: Activate checkpointer for step " << m_stepSync.agreed << std::endl;

                m_checkpointManager.scheduleCheckpoint(m_stepSync.agreed);
            }

            if(haltAllRanks)
            {
                if(m_verboseLogging)
                    std::cout << "RAISE: Shutdown simulation at step " << m_stepSync.agreed << std::endl;

                Environment<>::get().RunDescription().setStepCount(m_stepSync.agreed);
            }

            signal::release(checkpointDue, haltAllRanks);
            m_state = Finished;
            return true;
        }

        ~Signal() override
        {
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        std::string toString() override
        {
            return std::string("Signal at stage") + std::to_string(m_state);
        }

    private:
        T_CheckpointManager& m_checkpointManager;
        uint32_t m_stopRequestCount = 0u;
        uint32_t m_checkpointRequestCount = 0u;

        struct StepAgreement
        {
            uint32_t requested = 0u;
            uint32_t agreed = 0u;
            MPI_Request request = MPI_REQUEST_NULL;
        };
        StepAgreement m_stepSync;

        struct SignalAgreement
        {
            std::array<uint32_t, 2u> localFlags = {0u, 0u};
            std::array<uint32_t, 2u> reducedCounts = {0u, 0u};
            MPI_Request request = MPI_REQUEST_NULL;
        };
        SignalAgreement m_signalSync;

        enum TaskPhaseType
        {
            Finished,
            Init,
            AwaitMpiReduction,
            ProcessSignals
        };

        enum SignalRequestKind
        {
            wantsStop,
            checkpointRequested
        };

        TaskPhaseType m_state = Finished;
        bool m_verboseLogging = false;
    };

}
