#pragma once

// Compile check only (build/Makefile devcheck objects): electrons and ions with density factors, for the seeding
// pipeline (ParticleSeeding.x.cpp) with every density profile and in-cell start of density_param.hpp/particle_param.hpp.
#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

namespace plasmasim
{
    using StandardSpeciesAttributes = MakeList_t<position<position_code>, momentum, weighting>;
    using IonAttributeList = MakeList_t<StandardSpeciesAttributes, heldElectrons>;

    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);
    value_slot(scalar_X, ElectronDensityFactor, 1.5);
    using ElectronFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>,
        relativeDensity<ElectronDensityFactor>>;
    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;

    value_slot(scalar_X, IonMassFactor, 22032.0);
    value_slot(scalar_X, IonChargeFactor, -1.0);
    value_slot(scalar_X, IonDensityFactor, 0.5);
    using IonFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
        relativeDensity<IonDensityFactor>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesC_t>>;
    using CODE_Ions = SpeciesBuffer<ACCLIB_CSTRING("i"), IonFlagList, IonAttributeList>;

    using AllSpeciesList = MakeList_t<CODE_Electrons, CODE_Ions>;
}
