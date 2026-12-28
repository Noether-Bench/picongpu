
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace gridDerivation = particles::particleFieldDerivation;

    using ChargeGrid_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::ChargePerVolume>;

    using EnergyGrid_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::EnergyPerVolume>;

    using FieldScratchSolvers = MakeList_t<ChargeGrid_Seq, EnergyGrid_Seq>;



    using NativeSavedFields = MakeList_t<ElectricField, MagneticField>;

    using SavedFieldList = MakeList_t<NativeSavedFields, FieldScratchSolvers>;


    using SavedParticleList = AllSpeciesList;

}
