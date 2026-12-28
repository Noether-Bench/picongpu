
#pragma once

#include <boost/metaparse/string.hpp>

#include <array>
#include <string>

namespace acclib
{
    namespace meta
    {
        template<char... T_c>
        struct String
        {
            static auto str() -> std::string
            {
                return std::string(
                    std::array<char, sizeof...(T_c) + 1>({T_c...,
                                                          0})
                        .data());
            }
        };

        namespace internal
        {
            template<typename T>
            struct StringFromMetaparse;

            template<char... T_c>
            struct StringFromMetaparse<boost::metaparse::string<T_c...>>
            {
                using type = String<T_c...>;
            };
        }

#define ACCLIB_CSTRING(str) typename ::acclib::meta::internal::StringFromMetaparse<BOOST_METAPARSE_STRING(str)>::type

    }
}
