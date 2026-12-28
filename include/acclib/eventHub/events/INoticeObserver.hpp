
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    class INoticeData;

    class INoticeObserver
    {
    public:
        virtual ~INoticeObserver() = default;

        virtual void event(id_t passiveTaskKey, EventType type, INoticeData* data) = 0;
    };

}
