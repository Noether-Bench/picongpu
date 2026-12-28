
#pragma once

#ifndef ACCLIB_UNROLL
#    define ACCLIB_PRAGMA(x) _Pragma(#x)

#    if defined(__clang__) || defined(__INTEL_LLVM_COMPILER) || defined(__NVCC__)
#        define ACCLIB_UNROLL(var) ACCLIB_PRAGMA(unroll var)
#    elif defined(__INTEL_COMPILER)
#        define ACCLIB_UNROLL(var) ACCLIB_PRAGMA(unroll(var))
#    elif defined(__GNUG__)
#        define ACCLIB_UNROLL(var)
#    elif defined(_MSC_VER)
#        define ACCLIB_UNROLL(var)
#    else
#        define ACCLIB_UNROLL(var)
#        warning ACCLIB_UNROLL is not implemented for your compiler
#    endif
#endif
