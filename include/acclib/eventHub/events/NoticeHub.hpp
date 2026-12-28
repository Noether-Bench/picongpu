
#pragma once

#include "acclib/eventHub/events/INoticeObserver.hpp"
#include "acclib/eventHub/events/INoticeData.hpp"
#include "acclib/types.hpp"

#include <set>

namespace acclib
{
    class INoticeData;
    class INoticeObserver;

    class NoticeHub
    {
    public:
        virtual ~NoticeHub() = default;

        void attachSubscriber(INoticeObserver* event)
        {
            subscribers.insert(event);
        }

        void detachSubscriber(INoticeObserver* event)
        {
            subscribers.erase(event);
        }

        void notify(id_t passiveTaskKey, EventType type, INoticeData* data);

    private:
        std::set<INoticeObserver*> subscribers;
    };

}
