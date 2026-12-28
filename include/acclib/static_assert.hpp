

#pragma once

#include "acclib/preprocFunctions.hpp"

#include <boost/mpl/assert.hpp>

namespace acclib
{
    struct AssertFailure
    {
    };

    template<typename T_Item = AssertFailure>
    struct AssertInfoTypeOf
    {
        using type = T_Item;
    };
}

#if ALPAKA_LANG_CUDA && ALPAKA_COMP_CLANG_CUDA || ALPAKA_COMP_HIP || ALPAKA_COMP_ONEAPI_CXX
#    define ACCLIB_STATIC_ASSERT_MSG_DO2(acclib_cond, acclib_msg, acclib_unique_id, acclib_typeInfo)                       \
        static_assert(acclib_cond, #acclib_msg)
#else
#    define ACCLIB_STATIC_ASSERT_MSG_DO2(acclib_cond, acclib_msg, acclib_unique_id, acclib_typeInfo)                       \
        BOOST_MPL_ASSERT_MSG(                                                                                         \
            acclib_cond,                                                                                               \
            ACCLIB_JOIN(acclib_msg, ACCLIB_JOIN(_________, acclib_unique_id)),                                            \
            (acclib_typeInfo))
#endif

#define ACCLIB_STATIC_ASSERT_MSG(acclib_cond, acclib_msg, ...)                                                           \
    ACCLIB_STATIC_ASSERT_MSG_DO2(                                                                                      \
        acclib_cond,                                                                                                   \
        acclib_msg,                                                                                                    \
        __COUNTER__,                                                                                                  \
        typename acclib::AssertInfoTypeOf<__VA_ARGS__>::type)

#define ACCLIB_STATIC_ASSERT(acclib_cond) ACCLIB_STATIC_ASSERT_MSG(acclib_cond, STATIC_ASSERTION_FAILURE, )

#define ACCLIB_CASSERT_MSG_TYPE(acclib_msg, acclib_typeInfo, ...)                                                        \
    ACCLIB_STATIC_ASSERT_MSG((__VA_ARGS__), acclib_msg, acclib_typeInfo)

#define ACCLIB_CASSERT_MSG(acclib_msg, ...) ACCLIB_STATIC_ASSERT_MSG((__VA_ARGS__), acclib_msg, )

#define ACCLIB_CASSERT(...) ACCLIB_STATIC_ASSERT((__VA_ARGS__))

#define ACCLIB_DEF_IN_NAMESPACE_MSG(acclib_msg, targetNs, var)                                                           \
    namespace acclib_msg                                                                                               \
    {                                                                                                                 \
        using targetNs::var;                                                                                           \
        namespace fallback                                                                                            \
        {                                                                                                             \
            struct var                                                                                                \
            {                                                                                                         \
                double d[9999];                                                                                       \
                char c;                                                                                               \
            };                                                                                                        \
        }                                                                                                             \
        using fallback::var;                                                                                          \
    }                                                                                                                 \
    ACCLIB_CASSERT_MSG(acclib_msg, ((sizeof(acclib_msg::var)) != (sizeof(acclib_msg::fallback::var))));
