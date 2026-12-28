

#pragma once

#include <acclib/dimensions/Definition.hpp>
#include <acclib/types.hpp>

#include <plasmasim/logging.hpp>

namespace plasmasim
{
    using namespace acclib;
}

#include "plasmasim/param/precision_param.hpp"
#include "plasmasim/param/dimension_param.hpp"
#if(ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
#    include "plasmasim/param/mallocMC_param.hpp"
#endif
#include "plasmasim/param/memory_param.hpp"
#include "plasmasim/param/random_param.hpp"
#include "plasmasim/param/physicalConstants_param.hpp"
#include "plasmasim/param/speciesConstants_param.hpp"
#include "plasmasim/param/simulation_param.hpp"
#include "plasmasim/dimless/simulation_scaled.hpp"
#include "plasmasim/param/speciesAttributes_param.hpp"
