
#pragma once


#include "acclib/workerTeam/workerTeam.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace memory
    {
        namespace shared
        {
            template<uint32_t T_declarationId, typename T_Item, typename T_Backend>
            DEVICE_INLINE T_Item& allocate(T_Backend const& acc)
            {
                auto& smem = ::alpaka::declareSharedVar<T_Item, T_declarationId>(acc);
                return smem;
            }

            template<uint32_t T_declarationId, typename T_Item, typename T_Backend, typename T_LockstepBlockSpec>
            DEVICE_INLINE T_Item& allocate(acclib::workerTeam::Worker<T_Backend, T_LockstepBlockSpec> const& worker)
            {
                auto& smem = ::alpaka::declareSharedVar<T_Item, T_declarationId>(worker.getAccelerator());
                return smem;
            }


        }
    }
}

#define ACCLIB_SMEM(execContext, varName, ...)                                                                         \
    auto& varName = acclib::memory::shared::allocate<__COUNTER__, __VA_ARGS__>(execContext)
