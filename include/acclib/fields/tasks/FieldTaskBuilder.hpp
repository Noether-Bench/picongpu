
#pragma once

#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/memory/buffers/Exchange.hpp"

namespace acclib
{
    class FieldTaskBuilder
    {
    public:
        template<class Field>
        JobTicket scheduleRecvInsert(Field& buffer, IJob* ownerTask = nullptr);

        template<class Field>
        JobTicket scheduleExchangeRecvInsert(
            Field& buffer,
            uint32_t exchange,
            IJob* ownerTask = nullptr);

        template<class Field>
        JobTicket scheduleSend(Field& buffer, IJob* ownerTask = nullptr);

        template<class Field>
        JobTicket scheduleExchangeSend(Field& buffer, uint32_t exchange, IJob* ownerTask = nullptr);

        static FieldTaskBuilder& sharedInstance()
        {
            static FieldTaskBuilder instance;
            return instance;
        }

    private:
        FieldTaskBuilder() = default;

        FieldTaskBuilder(FieldTaskBuilder const&) = default;
    };

}
