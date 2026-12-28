

#pragma once


#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

namespace plasmasim
{

    using StandardSpeciesAttributes = MakeList_t<position<position_code>, momentum, weighting, particleSerial>;

#ifndef PARAM_ENABLE_MOVER
#    define PARAM_ENABLE_MOVER 0
#endif
#ifndef PARAM_ENABLE_DEPOSIT
#    define PARAM_ENABLE_DEPOSIT 0
#endif



    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);
    value_slot(scalar_X, ElectronDensityScale, 10.0);

    using ElectronFlagList = MakeList_t<
#if (PARAM_ENABLE_MOVER == 1)
        particleMover<SelectedPusher>,
#endif
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
#if (PARAM_ENABLE_DEPOSIT == 1)
        current<SelectedCurrentSolver>,
#endif
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>,
        relativeDensity<ElectronDensityScale>

        >;

    using SpeciesElectron = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    value_slot(scalar_X, IonMassFactor, 10.0);
    value_slot(scalar_X, IonChargeFactor, -1.0);

    value_slot(scalar_X, IonDensityFactor, 10.0);

    using IonFlagList = MakeList_t<
#if (PARAM_ENABLE_MOVER == 1)
        particleMover<SelectedPusher>,
#endif
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
#if (PARAM_ENABLE_DEPOSIT == 1)
        current<SelectedCurrentSolver>,
#endif
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
        relativeDensity<IonDensityFactor>>;

    using IonSpecies = SpeciesBuffer<ACCLIB_CSTRING("i"), IonFlagList, StandardSpeciesAttributes>;


    using AllSpeciesList = MakeList_t<SpeciesElectron, IonSpecies>;

}
