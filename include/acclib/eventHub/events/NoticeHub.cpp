

#include "acclib/eventHub/events/NoticeHub.hpp"

namespace acclib
{
    void NoticeHub::notify(id_t passiveTaskKey, EventType type, INoticeData* data)
    {
        auto iter = subscribers.begin();
        for(; iter != subscribers.end(); iter++)
        {
            if(*iter != nullptr)
                (*iter)->event(passiveTaskKey, type, data);
        }
        subscribers.clear();

    }

}
