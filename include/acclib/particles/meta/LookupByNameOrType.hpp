
#pragma once

#include "acclib/meta/LookupFailurePolicies.hpp"
#include "acclib/traits/StaticNameOf.hpp"

#include <boost/mpl/apply.hpp>

#include <type_traits>

namespace acclib
{
    namespace particles
    {
        namespace meta
        {
            template<
                typename T_TypeSequence,
                typename T_TagKey,
                typename T_MissingKeyPolicy = acclib::faultPolicies::ThrowMissingValue>
            struct LookupByNameOrType
            {
                using MissingKeyPolicy = T_MissingKeyPolicy;

                template<typename T_Value>
                struct MatchesTypeOrName
                {
                    static constexpr bool value = std::is_same_v<T_TagKey, T_Value>
                                                  || std::is_same_v<acclib::traits::NameStringOf_t<T_Value>, T_TagKey>;
                };

                using MatchingSeq = mp_copy_if<T_TypeSequence, MatchesTypeOrName>;

                using type = typename mp_if<
                    mp_empty<MatchingSeq>,
                    boost::mpl::apply<MissingKeyPolicy, T_TypeSequence, T_TagKey>,
                    mp_defer<mp_front, MatchingSeq>>::type;
            };

            template<
                typename T_TypeSequence,
                typename T_TagKey,
                typename T_MissingKeyPolicy = acclib::faultPolicies::ThrowMissingValue>
            using LookupByNameOrType_t = typename LookupByNameOrType<T_TypeSequence, T_TagKey, T_MissingKeyPolicy>::type;

        }
    }
}
