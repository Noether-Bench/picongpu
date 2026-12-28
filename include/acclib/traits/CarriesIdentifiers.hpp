
#pragma once

#include "acclib/meta/MetaListLib.hpp"
#include "acclib/traits/TagPresence.hpp"

namespace acclib
{
    namespace traits
    {
        template<typename T_Wrapper, typename T_IdentifierList>
        struct CarriesIdentifiers
        {
            template<typename T>
            using Predicate = typename TagPresence<T_Wrapper, T>::type;

            using type = acclib::mp_all_of<T_IdentifierList, Predicate>;
        };

        template<typename T_Wrapper, typename T_IdentifierList>
        bool carriesIdentifiers(T_Wrapper const&, T_IdentifierList const&)
        {
            return CarriesIdentifiers<T_Wrapper, T_IdentifierList>::type::value;
        }

    }
}
