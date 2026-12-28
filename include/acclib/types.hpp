
#pragma once


#define TYPE_LIST_MAX_ENTRIES 20
#define TYPE_MAP_MAX_ENTRIES 20

#include <alpaka/alpaka.hpp>

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
#    include <mallocMC/mallocMC.hpp>
#endif


#include <acclib/boost_compat.hpp>

#include "acclib/backendHelper/CallChecks.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/attribute/Constexpr.hpp"
#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/debug/AccLibVerbose.hpp"
#include "acclib/dimensions/Definition.hpp"
#include "acclib/eventHub/EventType.hpp"
#include "acclib/memory/Align.hpp"
#include "acclib/meta/MetaListLib.hpp"
#include "acclib/preprocFunctions.hpp"
#include "acclib/type/Region.hpp"
#include "acclib/type/Exchange.hpp"
#include "acclib/type/Integral.hpp"

#include <alpaka/alpaka.hpp>

#include <boost/filesystem.hpp>

namespace acclib
{
}
