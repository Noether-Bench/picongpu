

#pragma once

#include "plasmasim/plugins/farFieldEmission/param.hpp"

#include <acclib/debug/VerboseLogMacros.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            DEFINE_LOG_CLASS(PlasmaSimVerboseRadiation)
            (
                DEFINE_LOG_LEVEL(0, SILENT); DEFINE_LOG_LEVEL(1, MODEL_EVENTS); DEFINE_LOG_LEVEL(2, RUN_STATE);
                DEFINE_LOG_LEVEL(4, ALLOCATION);
                DEFINE_LOG_LEVEL(8, SEVERE);)
                (SILENT::lvl | CODE_VERBOSE_EMISSION);

        }
    }
}
