
#pragma once

#include "acclib/eventHub/events/NoticeHub.hpp"

namespace acclib
{
    class NoticeHub;

    class INoticeData
    {
    public:
        INoticeData(NoticeHub* task) : task(task)
        {
        }

        virtual ~INoticeData() = default;

        NoticeHub* getNoticeHub()
        {
            return task;
        }

    protected:
        NoticeHub* task;
    };

}
