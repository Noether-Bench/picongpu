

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

    using IonAttributeSeq = MakeList_t<StandardSpeciesAttributes, heldElectrons>;




    value_slot(scalar_X, ElectronMassFactor, 1.0);
    value_slot(scalar_X, ElectronChargeFactor, 1.0);

    using ElectronFlagList = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<ElectronMassFactor>,
        relativeCharge<ElectronChargeFactor>>;

    using SpeciesElectron = SpeciesBuffer<ACCLIB_CSTRING("e"), ElectronFlagList, StandardSpeciesAttributes>;


    value_slot(scalar_X, MassRatioSpeciesH, 1836.152672);
    value_slot(scalar_X, ChargeRatioSpeciesH, -1.0);

    value_slot(scalar_X, DensityRatioSpeciesH, 25. / 158.);


#ifndef PARAM_IONIZATION_SCHEME
#    define PARAM_IONIZATION_SCHEME None
#endif
    using ParticleFlagsSpeciesH = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<MassRatioSpeciesH>,
        relativeCharge<ChargeRatioSpeciesH>,
        relativeDensity<DensityRatioSpeciesH>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesH_t>,
        bindingEnergies<ionizerModels::ionEnergyTable::AU::SpeciesH_t>,
        screenedCharges<ionizerModels::screenedCharges::SpeciesH_t>,
        ionizationModels<MakeList_t<
            particles::ionizerModels::BarrierEffectiveZ<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::TunnelRateLinPol<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::AverageCharge<SpeciesElectron>>>>;

    using SpeciesH = SpeciesBuffer<ACCLIB_CSTRING("H"), ParticleFlagsSpeciesH, IonAttributeSeq>;


    value_slot(scalar_X, MassRatioSpeciesC, 22032.0);
    value_slot(scalar_X, ChargeRatioSpeciesC, -6.0);

    value_slot(scalar_X, DensityRatioSpeciesC, 21. / 158.);

    using ParticleFlagsSpeciesC = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<MassRatioSpeciesC>,
        relativeCharge<ChargeRatioSpeciesC>,
        relativeDensity<DensityRatioSpeciesC>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesC_t>,
        bindingEnergies<ionizerModels::ionEnergyTable::AU::SpeciesC_t>,
        screenedCharges<ionizerModels::screenedCharges::SpeciesC_t>,
        ionizationModels<MakeList_t<
            particles::ionizerModels::BarrierEffectiveZ<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::TunnelRateLinPol<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::AverageCharge<SpeciesElectron>>>>;

    using SpeciesC = SpeciesBuffer<ACCLIB_CSTRING("C"), ParticleFlagsSpeciesC, IonAttributeSeq>;


    value_slot(scalar_X, MassRatioSpeciesN, 25716.852);
    value_slot(scalar_X, ChargeRatioSpeciesN, -7.0);

    value_slot(scalar_X, DensityRatioSpeciesN, 1. / 158.);

    using ParticleFlagsSpeciesN = MakeList_t<
        particleMover<SelectedPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>,
        current<SelectedCurrentSolver>,
        relativeMass<MassRatioSpeciesN>,
        relativeCharge<ChargeRatioSpeciesN>,
        relativeDensity<DensityRatioSpeciesN>,
        protonNumbers<ionizerModels::protonNumbers::SpeciesN_t>,
        bindingEnergies<ionizerModels::ionEnergyTable::AU::SpeciesN_t>,
        screenedCharges<ionizerModels::screenedCharges::SpeciesN_t>,
        ionizationModels<MakeList_t<
            particles::ionizerModels::BarrierEffectiveZ<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::TunnelRateLinPol<SpeciesElectron, particles::ionizerModels::current::PARAM_IONIZATION_SCHEME>,
            particles::ionizerModels::AverageCharge<SpeciesElectron>>>>;

    using SpeciesN = SpeciesBuffer<ACCLIB_CSTRING("N"), ParticleFlagsSpeciesN, IonAttributeSeq>;


    using ParticleFlagsSampler = MakeList_t<
        particleMover<particles::mover::FieldReadPusher>,
        shape<SelectedShape>,
        interpolation<SelectedFieldInterp>>;

    using SamplerSpecies
        = SpeciesBuffer<ACCLIB_CSTRING("probe"), ParticleFlagsSampler, MakeList_t<position<position_code>, fieldSampleB, fieldSampleE>>;


    using AllSpeciesList = MakeList_t<SpeciesElectron, SpeciesH, SpeciesC, SpeciesN, SamplerSpecies>;

}
