
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

#include <boost/mpl/vector.hpp>

namespace plasmasim
{
    using FieldScratchSolvers = MakeList_t<>;


    using NativeSavedFields = MakeList_t<>;

    using SavedFieldList = MakeList_t<>;


    using SavedParticleList = MakeList_t<>;

}
