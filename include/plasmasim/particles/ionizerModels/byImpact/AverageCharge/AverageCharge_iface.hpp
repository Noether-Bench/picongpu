
#pragma once

#include <acclib/types.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            template<typename T_IonizerRule, typename T_ProducedSpecies, typename T_SrcParticleGroup = boost::mpl::_1>
            struct AverageCharge_Impl;

            template<typename T_ProducedSpecies>
            struct AverageCharge
            {
                using IonizerRule = particles::ionizerModels::AlgorithmAverageCharge;
                using type = AverageCharge_Impl<IonizerRule, T_ProducedSpecies>;
            };

        }
    }
}
