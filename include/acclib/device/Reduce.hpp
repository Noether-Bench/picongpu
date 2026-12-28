
#pragma once


#include "acclib/device/reduce/Kernel.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/math/operation.hpp"
#include "acclib/memory/buffers/GridStore.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/traits/ElementTypeOf.hpp"
#include "acclib/types.hpp"

#include <memory>
#include <type_traits>

namespace acclib
{
    namespace device
    {
        class Reduce
        {
        public:
            static constexpr uint32_t defaultSharedBytes = 4 * 1024;

            HOST_INLINE Reduce(uint32_t const byte, uint32_t const sharedScratchBytes = defaultSharedBytes)
                : byte(byte)
                , sharedScratchBytes(sharedScratchBytes)
            {
            }

            void ensureScratchBuffer()
            {
                if(!partialBuffer)
                    partialBuffer = std::make_unique<GridStore<char, AXES1>>(NdVector<AXES1>(byte));
            }

            template<class Functor, typename Src>
            HOST_INLINE typename traits::ElementTypeOf<Src>::ValueType operator()(Functor func, Src src, uint32_t n)
            {
                using Type = typename std::remove_const_t<
                    typename std::remove_reference_t<typename traits::ElementTypeOf<Src>::ValueType>>;

                uint32_t lanesPerBlock = sharedLimitedBlockThreads(n, sizeof(Type));

                uint32_t buffer_capacity = byte / sizeof(Type);

                uint32_t threads
                    = buffer_capacity * lanesPerBlock
                      * 2;


                if(threads > n)
                    threads = n;

                ensureScratchBuffer();

                auto* dest = (Type*) partialBuffer->getDeviceStore().data();

                uint32_t blocks = threads / 2 / lanesPerBlock;
                if(blocks == 0)
                    blocks = 1;
                launchReduceKernel<Type>(
                    blocks,
                    lanesPerBlock,
                    lanesPerBlock * sizeof(Type),
                    src,
                    n,
                    dest,
                    func,
                    acclib::math::operation::Assign());
                n = blocks;
                lanesPerBlock = sharedLimitedBlockThreads(n, sizeof(Type));
                blocks = n / 2 / lanesPerBlock;
                if(blocks == 0 && n > 1)
                    blocks = 1;


                while(blocks != 0)
                {
                    if(blocks > 1)
                    {
                        uint32_t consumedBlocks = ceil((double) blocks / lanesPerBlock);
                        uint32_t pendingBlocks = blocks - consumedBlocks;
                        uint32_t remainingElements = n - (consumedBlocks * lanesPerBlock);
                        Type* srcPtr = dest + (consumedBlocks * lanesPerBlock);

                        launchReduceKernel<Type>(
                            pendingBlocks,
                            lanesPerBlock,
                            lanesPerBlock * sizeof(Type),
                            srcPtr,
                            remainingElements,
                            dest,
                            func,
                            func);
                        blocks = consumedBlocks * lanesPerBlock;
                    }
                    else
                    {
                        launchReduceKernel<Type>(
                            blocks,
                            lanesPerBlock,
                            lanesPerBlock * sizeof(Type),
                            dest,
                            n,
                            dest,
                            func,
                            acclib::math::operation::Assign());
                    }

                    n = blocks;
                    lanesPerBlock = sharedLimitedBlockThreads(n, sizeof(Type));
                    blocks = n / 2 / lanesPerBlock;
                    if(blocks == 0 && n > 1)
                        blocks = 1;
                }

                partialBuffer->downloadToHost();
                eventHub::currentTransactionEvent().awaitTaskDone();
                return *((Type*) (partialBuffer->getHostStore().data()));
            }

        private:
            HOST_INLINE uint32_t clampThreadCount(uint32_t threads)
            {
                if(threads >= 512)
                    return 512;
                if(threads >= 256)
                    return 256;
                if(threads >= 128)
                    return 128;
                if(threads >= 64)
                    return 64;
                if(threads >= 32)
                    return 32;
                if(threads >= 16)
                    return 16;
                if(threads >= 8)
                    return 8;
                if(threads >= 4)
                    return 4;
                if(threads >= 2)
                    return 2;

                return 1;
            }

            template<typename Type, typename... T_Args>
            HOST_INLINE void launchReduceKernel(uint32_t blocks, uint32_t threads, uint32_t sharedMemSize, T_Args&&... args)
            {
                if(threads >= 512u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<512u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 256u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<256u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 128u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<128u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 64u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<64u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 32u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<32u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 16u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<16u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 8u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<8u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 4u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<4u>(blocks, sharedMemSize)(args...);
                }
                else if(threads >= 2u)
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<2u>(blocks, sharedMemSize)(args...);
                }
                else
                {
                    ACCLIB_LOCKSTEP_KERNEL(reduce::Kernel<Type>{})
                        .template configSharedMem<1u>(blocks, sharedMemSize)(args...);
                }
            }

            HOST_INLINE uint32_t sharedLimitedBlockThreads(uint32_t n, uint32_t elementBytes)
            {
                uint32_t const sharedCapacity = sharedScratchBytes / elementBytes;
                return clampThreadCount(std::min(sharedCapacity, n));
            }

            uint32_t byte;
            uint32_t sharedScratchBytes = defaultSharedBytes;

            std::unique_ptr<GridStore<char, AXES1>> partialBuffer;
        };

    }
}
