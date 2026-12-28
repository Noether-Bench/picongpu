

#pragma once

#include "acclib/Environment.hpp"
#include "acclib/particles/tasks/ParticleTaskMaker.hpp"
#include "acclib/particles/tasks/TaskPullParticles.hpp"
#include "acclib/particles/tasks/TaskPushParticles.hpp"
#include "acclib/particles/tasks/TaskPullExchange.hpp"
#include "acclib/particles/tasks/TaskPushExchange.hpp"

namespace acclib
{
    template<class PtclBase>
    inline JobTicket ParticleTaskMaker::createTaskPullParticles(PtclBase& ptclBase, IJob* ownerTask)
    {
        auto* task = new TaskPullParticles<PtclBase>(ptclBase);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class PtclBase>
    inline JobTicket ParticleTaskMaker::createTaskPullExchange(
        PtclBase& ptclBase,
        uint32_t exchange,
        IJob* ownerTask)
    {
        auto* task = new TaskPullExchange<PtclBase>(ptclBase, exchange);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class PtclBase>
    inline JobTicket ParticleTaskMaker::createTaskPushParticles(PtclBase& ptclBase, IJob* ownerTask)
    {
        auto* task = new TaskPushParticles<PtclBase>(ptclBase);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }

    template<class PtclBase>
    inline JobTicket ParticleTaskMaker::createTaskPushExchange(
        PtclBase& ptclBase,
        uint32_t exchange,
        IJob* ownerTask)
    {
        auto* task = new TaskPushExchange<PtclBase>(ptclBase, exchange);

        return Environment<>::get().Factory().launchJob(*task, ownerTask);
    }


}
