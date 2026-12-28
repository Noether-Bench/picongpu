
#pragma once

#include "acclib/eventHub/events/JobTicket.hpp"

namespace acclib
{
    namespace communication
    {
        template<bool T_enabled>
        struct BoolTag;

        template<typename T_Payload, typename T_Selector = BoolTag<true>>
        struct AsyncSpeciesExchange;

        template<typename T_Payload>
        struct DeferredTransfer : public AsyncSpeciesExchange<T_Payload>
        {
        };

        template<typename T_Payload>
        JobTicket asyncExchange(T_Payload& data, JobTicket parent)
        {
            return DeferredTransfer<T_Payload>()(data, parent);
        }

    }
}
