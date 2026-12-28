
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




    value_slot(scalar_X, PhotonRelativeMass, 0.0);
    value_slot(scalar_X, PhotonRelativeCharge, 0.0);

    using PhotonSpeciesFlags = MakeList_t<
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<PhotonRelativeMass>,
        relativeCharge<PhotonRelativeCharge>>;

    using CODE_Photons = SpeciesBuffer<ACCLIB_CSTRING("y"), PhotonSpeciesFlags, StandardSpeciesAttributes>;



    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);

    using ElectronFlagList = MakeList_t<
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>,

        photonEmission<CODE_Photons>>;

    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    using AllSpeciesList = MakeList_t<CODE_Electrons, CODE_Photons>;

}
