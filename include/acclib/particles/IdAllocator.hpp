
#pragma once

#include "acclib/algorithms/bitReverse.hpp"
#include "acclib/kernel/atomic.hpp"
#include "acclib/workerTeam/Kernel.hpp"
#include "acclib/memory/buffers/HostDeviceStore.hpp"
#include "acclib/types.hpp"

#include <bit>

namespace acclib
{
    struct IdCounter
    {
        template<typename T_Executor>
        HOST_DEVICE_INLINE uint64_t takeNextId(T_Executor const& worker)
        {
            return kernel::concurrentIncrement(worker, nextFreeId, ::alpaka::hierarchy::Grids());
        }

        template<typename T_Executor>
        HOST_DEVICE_INLINE uint64_t fetch(T_Executor const& worker)
        {
            return alpaka::atomicCas(worker.getAccelerator(), nextFreeId, uint64_t{0u}, uint64_t{0u});
        }

        uint64_t* nextFreeId;
    };

    class IdAllocator : public IManagedData
    {
    public:
        struct State
        {
            uint64_t nextFreeId;
            uint64_t firstId;
            uint64_t maxRankCount;
        };

        void synchronize() override
        {
            idStore.downloadToHost();
        };

        DatasetKey getSimDataId() override
        {
            return name;
        }

        auto getDeviceCounter()
        {
            return IdCounter{idStore.getDeviceStore().data()};
        }

        State readState()
        {
            idStore.downloadToHost();
            return State{*idStore.getHostStore().data(), m_firstId, m_maxRankCount};
        }

        uint64_t allocateHostId()
        {
            HostDeviceStore<uint64_t, 1> newIdStore(NdVector<1>(1));

            auto kernel = [] ALPAKA_FN_ACC(auto const& worker, auto uniqueIdSource, uint64_t* nextFreeId) -> void
            { *nextFreeId = uniqueIdSource.takeNextId(worker); };
            ACCLIB_LOCKSTEP_KERNEL(kernel).config<1>(1)(getDeviceCounter(), newIdStore.getDeviceStore().data());
            newIdStore.downloadToHost();
            return *newIdStore.getHostStore().data();
        }

        void writeState(State const& state)
        {
            *idStore.getHostStore().data() = state.nextFreeId;
            idStore.copyHostToDevice();
            m_firstId = state.firstId;
            if(m_maxRankCount < state.maxRankCount)
                m_maxRankCount = state.maxRankCount;
            log<libLog::INFO>("(Re-)Initialized IdAllocator with id=%1%/%2% and maxRankCount=%3%/%4%") % state.nextFreeId
                % state.firstId % state.maxRankCount % m_maxRankCount;
        }

        void reset()
        {
            writeState(State{.nextFreeId = m_firstId, .firstId = m_firstId, .maxRankCount = m_maxRankCount});
        }

        IdAllocator(DatasetKey allocatorName, uint64_t procIndex, uint64_t mpiRankCount)
            : name(allocatorName)
            , idStore(NdVector<1>{1})
        {
            auto firstId = bitReverse(procIndex);
            State state{firstId, firstId, mpiRankCount};
            writeState(state);
        }

        bool hasOverflowed()
        {
            State presentIdState = readState();
            auto const rankBits = std::bit_width(presentIdState.maxRankCount - 1);
            static constexpr int32_t typeBitWidth = sizeof(presentIdState.maxRankCount) * CHAR_BIT;

            uint64_t nextFreeId = presentIdState.nextFreeId;
            nextFreeId ^= presentIdState.firstId;
            nextFreeId >>= typeBitWidth - rankBits;

            return nextFreeId != 0;
        }

    private:
        uint64_t m_maxRankCount = 0;
        uint64_t m_firstId = 0;
        DatasetKey name;

        acclib::HostDeviceStore<uint64_t, 1> idStore;
    };

}
