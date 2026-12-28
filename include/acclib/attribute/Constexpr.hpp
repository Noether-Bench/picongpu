
#pragma once


#ifdef _MSC_VER
#    define ACCLIB_CONSTEXPR_CAPTURE static constexpr
#elif (defined __GNUC__) && (__GNUC__ > 7) && (__GNUC__ <= 9)
#    define ACCLIB_CONSTEXPR_CAPTURE static constexpr
#else
#    define ACCLIB_CONSTEXPR_CAPTURE constexpr
#endif
