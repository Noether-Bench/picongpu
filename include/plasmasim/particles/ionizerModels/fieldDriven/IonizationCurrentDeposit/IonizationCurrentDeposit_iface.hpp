
#pragma once

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            namespace current
            {
                struct EnergyBalanced;
                struct None;
            }
            template<typename T_ProducedSpecies, unsigned T_DimensionCount, typename T_ElectronCurrentModel>
            struct IonizationCurrentDeposit;
        }
    }
}
