
#pragma once


#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>


#ifndef PARAM_EMISSION_ENABLED
#    define PARAM_EMISSION_ENABLED 0
#endif


namespace plasmasim
{

    using StandardSpeciesAttributes = MakeList_t<
        position<position_code>,
        momentum,
        weighting
#if (PARAM_EMISSION_ENABLED == 1)
        ,
        momentumPrevious
#endif
        >;




    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);

    using ElectronFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>>;

    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    value_slot(scalar_X, IonMassFactor, 1836.152672);
    value_slot(scalar_X, IonChargeFactor, -1.0);

    value_slot(scalar_X, IonDensityFactor, 1.0);

    using IonFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
        relativeDensity<IonDensityFactor>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesH_t>>;

    using CODE_Ions = SpeciesBuffer<ACCLIB_CSTRING("i"), IonFlagList, StandardSpeciesAttributes>;


    using AllSpeciesList = MakeList_t<CODE_Electrons, CODE_Ions>;

}
