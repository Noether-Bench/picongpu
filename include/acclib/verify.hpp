

#pragma once

#include "acclib/debug/reportFailureAndAbort.hpp"

#include <cstdlib>

#define ACCLIB_VERIFY(expr) (!!(expr)) ? ((void) 0) : acclib::reportFailureAndAbort(#expr, __FILE__, __LINE__)

#define ACCLIB_VERIFY_MSG(expr, msg) (!!(expr)) ? ((void) 0) : acclib::reportFailureAndAbort(#expr, __FILE__, __LINE__, msg)

namespace acclib
{
    template<typename... T_FormatArgs>
    constexpr void device_check_report(bool isValid, T_FormatArgs&&... formatArgs)
    {
        if(!isValid)
        {
            printf(std::forward<T_FormatArgs>(formatArgs)...);
#if (ACCLIB_DEVICE_COMPILE == 1)
#    if ALPAKA_COMP_HIP
            __builtin_trap();
#    elif ALPAKA_LANG_CUDA
            __trap();
#    endif
#else
            throw std::runtime_error("verify_msg_device");
#endif
        }
    }
}

#define ACCLIB_DEVICE_VERIFY_MSG(expr, ...) acclib::device_check_report(!!(expr), __VA_ARGS__)
