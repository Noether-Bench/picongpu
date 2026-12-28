
#pragma once

#include "acclib/preprocFunctions.hpp"

#define __optimal_align__(byte)                                                                                       \
    alignas( \
 \
                                                                                                       \
            ACCLIB_MIN(ACCLIB_ROUND_UP_NEXT_POW2(byte), 16))

#define ACCLIB_ALIGN(var, ...) __optimal_align__(sizeof(__VA_ARGS__)) __VA_ARGS__ var
#define ACCLIB_ALIGN8(var, ...) alignas(8) __VA_ARGS__ var
