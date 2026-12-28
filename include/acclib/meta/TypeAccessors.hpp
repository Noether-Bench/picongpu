

#pragma once

#include "acclib/types.hpp"

#include <boost/mpl/placeholders.hpp>

namespace acclib
{
    namespace meta
    {
        namespace accessors
        {
            template<typename T = boost::mpl::_1>
            struct Identity
            {
                using type = T;
            };

        }

    }

    namespace meta
    {
        namespace accessors
        {
            template<typename T>
            struct First
            {
                using type = typename T::first;
            };

        }

    }

    namespace meta
    {
        namespace accessors
        {
            template<typename T>
            struct Second
            {
                using type = typename T::second;
            };

        }

    }

    namespace meta
    {
        namespace accessors
        {
            template<typename T = boost::mpl::_1>
            struct Type
            {
                using type = typename T::type;
            };

        }
    }
}
