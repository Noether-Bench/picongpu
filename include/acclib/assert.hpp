

#pragma once

#include "acclib/debug/reportFailureAndAbort.hpp"

#include <cassert>

#if defined(NDEBUG) || (ACCLIB_DEVICE_COMPILE == 1)

#    define ACCLIB_ASSERT(expr) ((void) 0)

#    define ACCLIB_ASSERT_MSG(expr, msg) ((void) 0)

#else

#    define ACCLIB_ASSERT(expr) (!!(expr)) ? ((void) 0) : acclib::reportFailureAndAbort(#expr, __FILE__, __LINE__)

#    define ACCLIB_ASSERT_MSG(expr, msg) (!!(expr)) ? ((void) 0) : acclib::reportFailureAndAbort(#expr, __FILE__, __LINE__, msg)

#endif

#if defined(NDEBUG) || (ACCLIB_DEVICE_COMPILE == 0)

#    define ACCLIB_DEVICE_ASSERT(expr) ((void) 0)

#    define ACCLIB_DEVICE_ASSERT_MSG(expr, ...) ((void) 0)

#else

#    define ACCLIB_DEVICE_ASSERT(expr) assert(expr)

#    define ACCLIB_DEVICE_ASSERT_MSG(expr, ...) (!!(expr)) ? ((void) 0) : (printf(__VA_ARGS__), assert(expr))
#endif
