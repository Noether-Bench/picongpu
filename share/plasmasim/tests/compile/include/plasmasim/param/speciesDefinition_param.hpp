
#pragma once


#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

namespace plasmasim
{

    using StandardSpeciesAttributes = MakeList_t<position<position_code>, momentum, weighting, fieldSampleE, fieldSampleB>;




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


    using AllSpeciesList = MakeList_t<CODE_Electrons>;

}
