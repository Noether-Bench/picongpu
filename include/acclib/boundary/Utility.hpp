
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/traits/ExchangeCount.hpp"
#include "acclib/type/Exchange.hpp"

namespace acclib
{
    namespace boundary
    {
        HOST_DEVICE_INLINE bool isFaceExchange(uint32_t exchangeMode)
        {
            return (X_GROUP_START % exchangeMode == 0);
        }

        HOST_INLINE bool isUpperSide(uint32_t exchangeMode)
        {
            if(!isFaceExchange(exchangeMode))
                throw std::runtime_error("isPositive() called for not axis aligned exchangeMode");
            return (exchangeMode % 2);
        }

        HOST_INLINE bool isLowerSide(uint32_t exchangeMode)
        {
            return !isUpperSide(exchangeMode);
        }

        HOST_INLINE uint32_t exchangeAxis(uint32_t exchangeMode)
        {
            if(!isFaceExchange(exchangeMode))
                throw std::runtime_error("exchangeAxis() called for not axis aligned exchangeMode");
            uint32_t axis = 0u;
            if(exchangeMode >= Y_GROUP_START && exchangeMode <= TOP)
                axis = 1u;
            if(exchangeMode >= Z_GROUP_START)
                axis = 2u;
            return axis;
        }

    }
}
