
#pragma once


#include "acclib/workerTeam.hpp"
#include "acclib/memory/buffers/GridStore.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/traits/ElementTypeOf.hpp"
#include "acclib/types.hpp"

#include <acclib/math/operation.hpp>

namespace acclib
{
    namespace device
    {
        namespace reduce
        {
            template<typename Type>
            struct Kernel
            {
                template<
                    typename T_InBuffer,
                    typename T_OutBuffer,
                    typename T_Callable,
                    typename T_OutFunctor,
                    typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_InBuffer const& sourceBuffer,
                    uint32_t const bufferSize,
                    T_OutBuffer outBuffer,
                    T_Callable func,
                    T_OutFunctor outFunctor) const
                {
                    auto const blockIdx = worker.blockDomainIndexND().x();
                    uint32_t const totalVirtualLanes
                        = worker.gridDomainSizeND().x() * worker.blockDomainSizeND().x();

                    Type* shared_pool = ::alpaka::getDynSharedMem<Type>(worker.getAccelerator());

                    this->operator()(worker, totalVirtualLanes, sourceBuffer, bufferSize, func, shared_pool, blockIdx);

                    workerTeam::makeLeader(worker)([&]() { outFunctor(worker, outBuffer[blockIdx], shared_pool[0]); });
                }

                template<typename T_InBuffer, typename T_Callable, typename T_SharedStore, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    size_t const reduceLaneCount,
                    T_InBuffer const& sourceBuffer,
                    size_t const bufferSize,
                    T_Callable const& func,
                    T_SharedStore& sharedMem,
                    size_t const blockIndex = 0u) const
                {
                    auto forEachLane = workerTeam::makeIndexSweep(worker);

                    auto reduceLaneIndices = forEachLane(
                        [&](uint32_t const linearIdx) -> uint32_t
                        { return blockIndex * T_Executor::blockDomainSize() + linearIdx; });

                    auto isActiveLane = forEachLane(
                        [&](auto reduceLaneIdx) -> bool { return reduceLaneIdx < bufferSize; },
                        reduceLaneIndices);

                    gatherStridedPartials(
                        worker,
                        forEachLane,
                        reduceLaneCount,
                        sourceBuffer,
                        bufferSize,
                        func,
                        sharedMem,
                        isActiveLane,
                        reduceLaneIndices);

                    worker.sync();

                    foldSharedPartials(worker, forEachLane, bufferSize, func, sharedMem, isActiveLane, reduceLaneIndices);
                }

                template<
                    typename T_Sweep,
                    typename T_InBuffer,
                    typename T_Callable,
                    typename T_SharedStore,
                    typename T_ActiveLanes,
                    typename T_LaneIndices,
                    typename T_Executor>
                DEVICE_INLINE static void gatherStridedPartials(
                    T_Executor const& worker,
                    T_Sweep const& forEachLane,
                    size_t const reduceLaneCount,
                    T_InBuffer const& sourceBuffer,
                    size_t const bufferSize,
                    T_Callable const& func,
                    T_SharedStore& sharedMem,
                    T_ActiveLanes& isActiveLane,
                    T_LaneIndices& reduceLaneIndices)
                {
                    forEachLane(
                        [&](uint32_t const idx, bool isActive, uint32_t reduceLaneIdx)
                        {
                            if(isActive)
                            {
                                Type partialResult = sourceBuffer[reduceLaneIdx];
                                for(uint32_t i = reduceLaneIdx + reduceLaneCount; i < bufferSize; i += reduceLaneCount)
                                    func(worker, partialResult, sourceBuffer[i]);
                                sharedMem[idx] = partialResult;
                            }
                        },
                        isActiveLane,
                        reduceLaneIndices);
                }

                template<
                    typename T_Sweep,
                    typename T_Callable,
                    typename T_SharedStore,
                    typename T_ActiveLanes,
                    typename T_LaneIndices,
                    typename T_Executor>
                DEVICE_INLINE static void foldSharedPartials(
                    T_Executor const& worker,
                    T_Sweep const& forEachLane,
                    size_t const bufferSize,
                    T_Callable const& func,
                    T_SharedStore& sharedMem,
                    T_ActiveLanes& isActiveLane,
                    T_LaneIndices& reduceLaneIndices)
                {
                    for(uint32_t live_count = T_Executor::blockDomainSize(); live_count != 1u;)
                    {
                        uint32_t const half_span = live_count / 2u;
                        live_count = (live_count + 1u) / 2u;

                        forEachLane(
                            [&](uint32_t const linearIdx, bool& isActive, uint32_t reduceLaneIdx)
                            {
                                isActive = (reduceLaneIdx < bufferSize)
                                           && !(linearIdx != 0u && linearIdx >= half_span);
                                if(isActive)
                                    func(worker, sharedMem[linearIdx], sharedMem[linearIdx + live_count]);
                            },
                            isActiveLane,
                            reduceLaneIndices);
                        worker.sync();
                    }
                }
            };

        }
    }
}
