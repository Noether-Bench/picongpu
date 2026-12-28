

#pragma once


#include <acclib/preprocessor/size.hpp>


#define ACCLIB_MIN(x, y) (((x) <= (y)) ? x : y)
#define ACCLIB_MAX(x, y) (((x) > (y)) ? x : y)


#define ACCLIB_JOIN_DO(x, y) x##y
#define ACCLIB_JOIN(x, y) ACCLIB_JOIN_DO(x, y)

#define ACCLIB_MAX_DO(what, x, y) (((x) > (y)) ? x what : y what)
#define ACCLIB_MIN_DO(what, x, y) (((x) < (y)) ? x what : y what)


#ifdef ACCLIB_PP_VARIADIC_ARG_COUNT
#    define ACCLIB_COUNT_ARGS_DEF(type, ...) (ACCLIB_PP_VARIADIC_ARG_COUNT(__VA_ARGS__))
#else
#    define ACCLIB_COUNT_ARGS_DEF(type, ...) (sizeof((type[]) {type{}, ##__VA_ARGS__}) / sizeof(type) - 1u)
#endif

#define ACCLIB_COUNT_ARGS(type, ...) ACCLIB_COUNT_ARGS_DEF(type, __VA_ARGS__)

#define ACCLIB_HAS_ARGS(...) (ACCLIB_COUNT_ARGS(int, __VA_ARGS__) > 0)

#define ACCLIB_ROUND_UP_NEXT_POW2(value)                                                                               \
    ((value) == 1                                                                                                     \
         ? 1                                                                                                          \
         : ((value) <= 2                                                                                              \
                ? 2                                                                                                   \
                : ((value) <= 4                                                                                       \
                       ? 4                                                                                            \
                       : ((value) <= 8 ? 8                                                                            \
                                       : ((value) <= 16 ? 16 : ((value) <= 32 ? 32 : ((value) <= 64 ? 64 : 128)))))))

#define ACCLIB_REMOVE_BRACKETS(...) __VA_ARGS__
