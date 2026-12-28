
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/traits/AliasUnwrap.hpp"

namespace acclib
{
    template<typename T_MetaValue>
    struct CopyValueTag
    {
        template<typename T_TargetParticleType, typename T_SrcParticleRecord>
        HOST_DEVICE_INLINE void operator()(T_TargetParticleType& outParticle, T_SrcParticleRecord const& sourceRecord) const
        {
            using ResolvedPolicy = typename acclib::traits::AliasUnwrap<T_MetaValue>::type;
            outParticle[T_MetaValue()] = ResolvedPolicy{}.duplicateValue(T_MetaValue{}, sourceRecord);
        }
    };

}
