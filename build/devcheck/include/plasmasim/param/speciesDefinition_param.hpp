#pragma once

// Compile check only (build/Makefile devcheck objects): every field and collisional ionizer with and without the
// ionization current, and an electron species that emits synchrotron photons.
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
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>,
        photonEmission<CODE_Photons>>;
    using CODE_Electrons = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;

    namespace devcheckIonizers
    {
        namespace im = particles::ionizerModels;
        using EB = im::current::EnergyBalanced;
        using NoJ = im::current::None;
        using List = MakeList_t<
            im::BSI<CODE_Electrons, EB>,
            im::BarrierEffectiveZ<CODE_Electrons, NoJ>,
            im::BarrierStarkShifted<CODE_Electrons, EB>,
            im::TunnelRateLinPol<CODE_Electrons, EB>,
            im::TunnelRateCircPol<CODE_Electrons, NoJ>,
            im::Tunnel<CODE_Electrons, EB>,
            im::AverageCharge<CODE_Electrons>>;
    }

    value_slot(scalar_X, IonMassFactor, 22032.0);
    value_slot(scalar_X, IonChargeFactor, -1.0);
    using IonFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<IonMassFactor>,
        relativeCharge<IonChargeFactor>,
        ionizationModels<devcheckIonizers::List>,
        bindingEnergies<ionizerModels::ionEnergyTable::AU::SpeciesC_t>,
        screenedCharges<ionizerModels::screenedCharges::SpeciesC_t>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesC_t>>;
    using CODE_Ions = SpeciesBuffer<ACCLIB_CSTRING("i"), IonFlagList, IonAttributeList>;

    using AllSpeciesList = MakeList_t<CODE_Electrons, CODE_Ions, CODE_Photons>;
}
