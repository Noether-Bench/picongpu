
#pragma once

#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationCurrentDeposit_iface.hpp"

#include <acclib/types.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            template<
                typename T_IonizerRule,
                typename T_ProducedSpecies,
                typename T_ElectronCurrentModel,
                typename T_SrcParticleGroup = boost::mpl::_1>
            struct Barrier_Impl;

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct BSI
            {
                using IonizerRule = particles::ionizerModels::AlgorithmBarrierSuppression;
                using type = Barrier_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct BarrierEffectiveZ
            {
                using IonizerRule = particles::ionizerModels::AlgorithmBarrierSuppressionScreened;
                using type = Barrier_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct BarrierStarkShifted
            {
                using IonizerRule = particles::ionizerModels::AlgorithmBarrierStarkShifted;
                using type = Barrier_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

        }
    }
}
