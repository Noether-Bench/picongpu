

#pragma once

#include "acclib/Environment_iface.hpp"

namespace acclib
{
    class ParticleTaskMaker
    {
    public:
        template<class PtclBase>
        JobTicket createTaskPullParticles(PtclBase& ptclBuffer, IJob* ownerTask = nullptr);

        template<class PtclBase>
        JobTicket createTaskPullExchange(
            PtclBase& ptclBase,
            uint32_t exchange,
            IJob* ownerTask = nullptr);

        template<class PtclBase>
        JobTicket createTaskPushParticles(PtclBase& ptclBase, IJob* ownerTask = nullptr);

        template<class PtclBase>
        JobTicket createTaskPushExchange(
            PtclBase& ptclBase,
            uint32_t exchange,
            IJob* ownerTask = nullptr);


    private:
        friend struct detail::Environment;

        static ParticleTaskMaker& sharedInstance()
        {
            static ParticleTaskMaker instance;
            return instance;
        }

        ParticleTaskMaker() = default;

        ParticleTaskMaker(ParticleTaskMaker const&) = default;
    };

}
