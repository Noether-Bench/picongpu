
#pragma once

#include <cstdint>

namespace acclib
{
    namespace eventHub
    {
        enum EventType
        {
            COMPLETE,
            COPY,
            SEND_DONE,
            RECV_DONE,
            BOOL_AND,
            STORE_VALUE,
            FETCH_VALUE,
            KERNEL,
            RAISE
        };

    }

    using namespace eventHub;
}
