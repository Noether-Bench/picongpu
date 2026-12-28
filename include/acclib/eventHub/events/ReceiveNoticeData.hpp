
#pragma once

#include "acclib/eventHub/events/INoticeData.hpp"

namespace acclib
{
    class ReceiveNoticeData : public INoticeData
    {
    public:
        ReceiveNoticeData(NoticeHub* task, size_t received_bytes) : INoticeData(task), received_bytes(received_bytes)
        {
        }

        size_t getReceivedBytes() const
        {
            return received_bytes;
        }

    private:
        size_t received_bytes;
    };

}
