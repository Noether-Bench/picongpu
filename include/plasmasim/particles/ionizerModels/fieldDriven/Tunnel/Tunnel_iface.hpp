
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
            struct Tunnel_Impl;

            template<typename T_ProducedSpecies, typename T_ElectronCurrentModel = current::None>
            struct Tunnel
            {
                using IonizerRule = particles::ionizerModels::AlgorithmTunnel;
                using type = Tunnel_Impl<IonizerRule, T_ProducedSpecies, T_ElectronCurrentModel>;
            };

        }
    }
}
