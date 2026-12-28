
#pragma once

#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationCurrentDeposit_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/fieldRateEval_iface.hpp"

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
            struct TunnelRate_Impl;

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct TunnelRateLinPol
            {
                static constexpr bool isLinear = true;
                using IonizerRule = particles::ionizerModels::AlgorithmTunnelRate<isLinear>;
                using type = TunnelRate_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct TunnelRateCircPol
            {
                static constexpr bool isLinear = false;
                using IonizerRule = particles::ionizerModels::AlgorithmTunnelRate<isLinear>;
                using type = TunnelRate_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

        }
    }
}
