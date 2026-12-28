
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace gridDerivation = particles::particleFieldDerivation;

    using ParticleDensity_Seq = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::CountPerVolume>;

    using ShellElectronDensity_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::BoundElectronPerVolume>;

    using ChargeGrid_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::ChargePerVolume>;

    using EnergyGrid_Seq
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::projectedAttributes::EnergyPerVolume>;

    using FieldScratchSolvers = MakeList_t<ParticleDensity_Seq, ShellElectronDensity_Seq, ChargeGrid_Seq, EnergyGrid_Seq>;



    using NativeSavedFields = MakeList_t<ElectricField, MagneticField, CurrentField>;

    using SavedFieldList = MakeList_t<NativeSavedFields, FieldScratchSolvers>;


    using SavedParticleList = MakeList_t<SamplerSpecies>;

}
