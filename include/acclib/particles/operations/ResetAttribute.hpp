
#pragma once

#include "acclib/identifier/value_slot.hpp"
#include "acclib/traits/AliasUnwrap.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_MetaValue>
    struct ResetAttribute
    {
        using Attribute = T_MetaValue;

        template<typename T_Executor, typename T_TargetParticleType>
        HOST_DEVICE_INLINE void operator()(T_Executor const& worker, IdCounter idCounter, T_TargetParticleType& outParticle) const
        {
            using ResolvedPolicy = typename acclib::traits::AliasUnwrap<Attribute>::type;
            outParticle[Attribute{}] = ResolvedPolicy{}.makeInitialValue(worker, idCounter);
        }
    };


}
