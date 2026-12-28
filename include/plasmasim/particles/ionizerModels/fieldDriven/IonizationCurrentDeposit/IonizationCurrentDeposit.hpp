
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationCurrentDeposit_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationResult.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizedCurrentShape.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/CurrentDensityFromEnergy.hpp"

#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            template<typename T_ProducedSpecies, unsigned T_DimensionCount, typename T_ElectronCurrentModel>
            struct IonizationCurrentDeposit
            {
                static constexpr bool depositsCurrent = std::is_same_v<T_ElectronCurrentModel, current::EnergyBalanced>;
                static_assert(
                    depositsCurrent || std::is_same_v<T_ElectronCurrentModel, current::None>,
                    "unknown electron current model");

                using CellValue_E = ElectricField::ValueType;

                template<typename T_Executor, typename T_CurrentFieldBox>
                HOST_DEVICE_INLINE void operator()(
                    [[maybe_unused]] T_Executor const& worker,
                    [[maybe_unused]] IonizationResult ionizeOutcome,
                    [[maybe_unused]] scalar_X const weighting,
                    [[maybe_unused]] vecD_X const pos,
                    [[maybe_unused]] CellValue_E eFieldScale,
                    [[maybe_unused]] T_CurrentFieldBox jBoxPtcl)
                {
                    if constexpr(depositsCurrent)
                    {
                        if(ionizeOutcome.fieldEnergyDrawn != 0.0_X)
                        {
                            vec3_X jIonizationPtcl
                                = CurrentDensityFromEnergy{}(eFieldScale, drawnEnergyInJoule(ionizeOutcome, weighting));
                            IonizedCurrentShape<T_ProducedSpecies, spatialDims>{}(worker, jIonizationPtcl, pos, jBoxPtcl);
                        }
                    }
                }

            private:
                HOST_DEVICE_INLINE static auto drawnEnergyInJoule(IonizationResult const& ionizeOutcome, scalar_X const weighting)
                {
                    return sim.scaledUnits.conv().hartreeEnergyToJoule(weighting * ionizeOutcome.fieldEnergyDrawn);
                }
            };
        }
    }
}
