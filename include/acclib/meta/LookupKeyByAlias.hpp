
#pragma once

#include "acclib/meta/conversion/ListToTable.hpp"
#include "acclib/meta/conversion/AliasEntry.hpp"
#include "acclib/meta/conversion/SelfPair.hpp"
#include "acclib/meta/LookupFailurePolicies.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/apply.hpp>

#include <type_traits>

namespace acclib
{
    template<typename T_TypeSequence, typename T_Key, typename T_MissingKeyPolicy = faultPolicies::ReturnType<>>
    struct LookupKeyByAlias
    {
    private:

        using MissingKeyPolicy = T_MissingKeyPolicy;
        using AliasTable = typename ListToTable<T_TypeSequence, AliasEntry<boost::mpl::_1>>::type;
        using KeyTable = typename ListToTable<T_TypeSequence, SelfPair<boost::mpl::_1>>::type;
        using CombinedTable = boost::mp11::mp_fold<AliasTable, KeyTable, boost::mp11::mp_map_insert>;
        using LookupResult = boost::mp11::mp_map_find<CombinedTable, T_Key>;

    public:
        using type = typename boost::mp11::mp_if<
            std::is_same<LookupResult, void>,
            boost::mpl::apply<MissingKeyPolicy, T_TypeSequence, T_Key>,
            boost::mp11::mp_defer<boost::mp11::mp_second, LookupResult>>::type;
    };

}
