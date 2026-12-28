
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace workerTeam
    {
        template<typename T_Item, typename T_Config>
        struct Variable;

        struct Idx
        {
            HOST_DEVICE_INLINE Idx(uint32_t const domainItemIndex, uint32_t const workerItemIndex)
                : workerItemPos(std::move(workerItemIndex))
                , domainItemPos(std::move(domainItemIndex))
            {
            }

            HOST_DEVICE_INLINE operator uint32_t() const
            {
                return domainItemPos;
            }

            template<typename T_Item, typename T_Config>
            friend struct Variable;

        private:
            HOST_DEVICE_INLINE uint32_t getWorkerItemPos() const
            {
                return workerItemPos;
            }

            ACCLIB_ALIGN(workerItemPos, uint32_t const);
            ACCLIB_ALIGN(domainItemPos, uint32_t const);
        };


    }
}
