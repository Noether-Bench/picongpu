
#pragma once

#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"
#include "acclib/fields/tasks/FieldTaskBuilder.hpp"
#include "acclib/fields/tasks/BufferTasks.hpp"
#include "acclib/fields/tasks/ExchangeTasks.hpp"

namespace acclib
{
    template<class Field>
    inline JobTicket FieldTaskBuilder::scheduleRecvInsert(Field& buffer, IJob* ownerTask)
    {
        auto* task = new RecvInsertTask<Field>(buffer);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class Field>
    inline JobTicket FieldTaskBuilder::scheduleExchangeRecvInsert(
        Field& buffer,
        uint32_t exchange,
        IJob* ownerTask)
    {
        auto* task = new ExchangeRecvInsertTask<Field>(buffer, exchange);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class Field>
    inline JobTicket FieldTaskBuilder::scheduleSend(Field& buffer, IJob* ownerTask)
    {
        auto* task = new BufferSendTask<Field>(buffer);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class Field>
    inline JobTicket FieldTaskBuilder::scheduleExchangeSend(
        Field& buffer,
        uint32_t exchange,
        IJob* ownerTask)
    {
        auto* task = new ExchangeSendTask<Field>(buffer, exchange);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }


}
