
#pragma once

#include <acclib/debug/VerboseLogMacros.hpp>

namespace plasmasim
{
#ifndef CODE_VERBOSE_LVL
#    define CODE_VERBOSE_LVL 0
#endif

    DEFINE_LOG_CLASS(PlasmaSimVerbose)
    (
        DEFINE_LOG_LEVEL(0, SILENT); DEFINE_LOG_LEVEL(1, MODEL_EVENTS); DEFINE_LOG_LEVEL(2, DECOMPOSITION); DEFINE_LOG_LEVEL(4, SEVERE);
        DEFINE_LOG_LEVEL(8, ALLOCATION);
        DEFINE_LOG_LEVEL(16, RUN_STATE);
        DEFINE_LOG_LEVEL(32, FILE_IO);)
        (SILENT::lvl | CODE_VERBOSE_LVL);


}
