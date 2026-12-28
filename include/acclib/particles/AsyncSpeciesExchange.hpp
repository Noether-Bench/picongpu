
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/communication/DeferredTransfer.hpp"
#include "acclib/particles/PtclStoreBase.hpp"
#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    template<typename T>
    struct HasParticleDataTag
    {
        static inline constexpr bool value = std::is_same_v<typename T::DataKindTag, PtclStoreTag>;
    };

    namespace communication
    {
        template<typename T_Payload>
        struct AsyncSpeciesExchange<T_Payload, BoolTag<HasParticleDataTag<T_Payload>::value>>
        {
            template<class T_SpeciesContainer>
            JobTicket operator()(T_SpeciesContainer& par, JobTicket event) const
            {
                JobTicket ret;
                eventHub::openTransaction(event);
                Environment<>::get().ParticleTaskMaker().createTaskPullParticles(par);
                ret = eventHub::closeTransaction();

                eventHub::openTransaction(event);
                Environment<>::get().ParticleTaskMaker().createTaskPushParticles(par);
                ret += eventHub::closeTransaction();
                return ret;
            }
        };

    }
}
