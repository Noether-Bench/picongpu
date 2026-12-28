
#pragma once

#include "acclib/debug/VerboseLogMacros.hpp"

#ifndef ACCLIB_VERBOSE_LVL
#    define ACCLIB_VERBOSE_LVL 0
#endif

namespace acclib
{
    DEFINE_LOG_CLASS(AccLibVerbose)
    (
        DEFINE_LOG_LEVEL(0, SILENT); DEFINE_LOG_LEVEL(1, ALLOCATION); DEFINE_LOG_LEVEL(2, INFO); DEFINE_LOG_LEVEL(4, SEVERE);
        DEFINE_LOG_LEVEL(8, MPI);
        DEFINE_LOG_LEVEL(16, DEVICE_RUNTIME);
        DEFINE_LOG_LEVEL(32, TRANSFER);
        DEFINE_LOG_LEVEL(64, EVENT);)
        (SILENT::lvl | ACCLIB_VERBOSE_LVL);

    using libLog = AccLibVerbose;

}
