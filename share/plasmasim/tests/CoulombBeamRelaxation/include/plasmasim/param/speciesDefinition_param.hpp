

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
    using IonAttributeSeq = MakeList_t<StandardSpeciesAttributes, heldElectrons>;



    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);
    value_slot(scalar_X, ElectronDensityScale, 10.0);

    using ElectronFlagList = MakeList_t<
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>,
        relativeDensity<ElectronDensityScale>

        >;

    using ElectronsSparse = SpeciesBuffer<ACCLIB_CSTRING("e_100"), ElectronFlagList, StandardSpeciesAttributes>;
    using ElectronsDense = SpeciesBuffer<ACCLIB_CSTRING("e_1000"), ElectronFlagList, StandardSpeciesAttributes>;


    value_slot(scalar_X, IonMassFactor, 10.0);
    value_slot(scalar_X, IonChargeFactor, -6.0);

    value_slot(scalar_X, IonDensityFactor, PARAM_ION_DENSITY_SCALE);

    using IonFlagList = MakeList_t<
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
        relativeDensity<IonDensityFactor>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesC_t>>;

    using IonsSparse = SpeciesBuffer<ACCLIB_CSTRING("i_100"), IonFlagList, IonAttributeSeq>;
    using IonsDense = SpeciesBuffer<ACCLIB_CSTRING("i_1000"), IonFlagList, IonAttributeSeq>;

    using AllSpeciesList = MakeList_t<ElectronsSparse, ElectronsDense, IonsSparse, IonsDense>;

}
