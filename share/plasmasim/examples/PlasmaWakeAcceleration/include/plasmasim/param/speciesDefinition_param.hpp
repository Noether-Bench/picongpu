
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

    using IonAttributeList = MakeList_t<
        StandardSpeciesAttributes
#if (PARAM_ENABLE_IONIZERS == 1)
        ,
        heldElectrons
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

    using IonFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
#if (PARAM_ENABLE_IONIZERS == 1)
        ionizationModels<MakeList_t<
            particles::ionizerModels::BarrierEffectiveZ<CODE_Electrons, particles::ionizerModels::current::None>,
            particles::ionizerModels::TunnelRateLinPol<CODE_Electrons, particles::ionizerModels::current::None>>>,
        bindingEnergies<ionizerModels::ionEnergyTable::AU::SpeciesH_t>,
        screenedCharges<ionizerModels::screenedCharges::SpeciesH_t>,
#endif
        protonNumbers<ionizerModels::protonNumbers::SpeciesH_t>>;

    using CODE_Ions = SpeciesBuffer<ACCLIB_CSTRING("i"), IonFlagList, IonAttributeList>;


#ifndef PARAM_WITH_IONS
#    define PARAM_WITH_IONS 0
#endif

    using AllSpeciesList = MakeList_t<
        CODE_Electrons
#if (PARAM_WITH_IONS == 1)
        ,
        CODE_Ions
#endif
        >;

}
