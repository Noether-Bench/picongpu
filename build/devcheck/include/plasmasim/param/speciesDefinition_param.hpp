/* Compile check only: the Bunch species with the transition-emission attribute, so that the
 * transition-emission plugin is instantiated by `make -C build`. Not used by the simulation. */

#pragma once


#include "plasmasim/particles/SpeciesBuffer.hpp"

#include <acclib/identifier/value_slot.hpp>
#include <acclib/meta/String.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

namespace plasmasim
{

#ifndef PARAM_KEEP_PREV_MOMENTUM
#    define PARAM_KEEP_PREV_MOMENTUM 0
#endif

    using StandardSpeciesAttributes = MakeList_t<
        position<position_code>,
        momentum,
        weighting,
        particleSerial,
        momentumPrevious,
        transitionEmissionMask
#if (PARAM_KEEP_PREV_MOMENTUM == 1)
        ,
        emissionMask
#endif
        >;




    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);

    using ElectronFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>>;

    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    using AllSpeciesList = MakeList_t<CODE_Electrons>;

}
