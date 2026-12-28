
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace gridDerivation = particles::particleFieldDerivation;

    using MeanEnergy_Seq = gridDerivation::CreateSuitable_t<
        AllSpeciesList,
        gridDerivation::mergedAttributes::MeanQuantity<gridDerivation::projectedAttributes::ParticleEnergy>>;
    using FieldScratchSolvers = MakeList_t<MeanEnergy_Seq>;


    using NativeSavedFields = MakeList_t<>;

    using SavedFieldList = MakeList_t<FieldScratchSolvers>;


    using SavedParticleList = MakeList_t<>;

}
