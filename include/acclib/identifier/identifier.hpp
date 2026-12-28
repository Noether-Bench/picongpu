
#pragma once

#include "acclib/preprocFunctions.hpp"
#include "acclib/types.hpp"

#define identifier(name, ...)                                                                                         \
    struct name                                                                                                       \
    {                                                                                                                 \
        __VA_ARGS__                                                                                                   \
    };                                                                                                                \
    constexpr name ACCLIB_JOIN(name, _)
