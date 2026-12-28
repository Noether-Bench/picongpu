
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace gridDerivation = particles::particleFieldDerivation;

    using ChargeGrid_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::ChargePerVolume>;

    using FieldScratchSolvers = MakeList_t<ChargeGrid_Seq>;



    using NativeSavedFields = MakeList_t<ElectricField, MagneticField, CurrentField>;

    using SavedFieldList = MakeList_t<NativeSavedFields>;


    using SavedParticleList = MakeList_t<>;

}
