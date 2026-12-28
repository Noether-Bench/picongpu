
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_ParticleGroup>
        struct ExchangeBufferSpecTrait
        {
            using PageType = typename T_ParticleGroup::PageType;
            using hasBufferSpec = typename FlagPresence<PageType, exchangeMemorySettings<>>::type;

            using type = acclib::mp_if<
                hasBufferSpec,
                typename acclib::traits::AliasUnwrap<
                    typename acclib::traits::FlagTypeLookup<PageType, exchangeMemorySettings<>>::type>::type,
                ::plasmasim::StandardExchangeMemCfg>;
        };

        template<typename T_ParticleGroup>
        using ExchangeBufferSpec_t = typename ExchangeBufferSpecTrait<T_ParticleGroup>::type;

    }
}
