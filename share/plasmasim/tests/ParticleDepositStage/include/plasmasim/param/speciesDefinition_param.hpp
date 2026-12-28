

#pragma once


#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

namespace plasmasim
{

    using StandardSpeciesAttributes = MakeList_t<position<position_code>, momentum, weighting>;



#ifndef PARAM_ENABLEMOVER
#    define PARAM_ENABLEMOVER 1
#endif


    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);

    using ElectronFlagList = MakeList_t<
#if (PARAM_ENABLEMOVER == 1)
        particleMover<SelectedPusher>,
#endif
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>>;

    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    value_slot(scalar_X, PositronMassScale, 1.0);
    value_slot(scalar_X, PositronChargeScale, -1.0);


    using SpeciesFlagsPositrons = MakeList_t<
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<PositronMassScale>,
        relativeCharge<PositronChargeScale>>;

    using CODE_Positrons = SpeciesBuffer<ACCLIB_CSTRING("p"), SpeciesFlagsPositrons, StandardSpeciesAttributes>;


    using AllSpeciesList = MakeList_t<CODE_Electrons, CODE_Positrons>;


}
