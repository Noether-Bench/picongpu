

#include "plasmasim/simulation/stage/IonizationStage.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/creation/creation.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/ionizerModels/byImpact/ionizationModels.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/ionizationModels.hpp"
#include "plasmasim/particles/traits/IonizerSetTrait.hpp"

#include <acclib/meta/IndexSweep.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        template<typename T_SpeciesArg, typename T_IonizerChoice>
        struct IonizerSchemeRunner
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using IonizerChoice = T_IonizerChoice;
            using PageType = typename ResolvedSpecies::PageType;

            using TargetSpecies = typename IonizerChoice::TargetSpecies;
            using TargetPageType = typename TargetSpecies::PageType;

            template<typename T_CellGeometry>
            HOST_INLINE void operator()(T_CellGeometry cellGeometry, uint32_t const currentStep) const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

                auto sourceSpeciesHandle = dc.get<ResolvedSpecies>(PageType::getName());
                auto destSpeciesPtr = dc.get<TargetSpecies>(TargetPageType::getName());

                IonizerChoice ionizerChoice(currentStep);

                creation::spawnParticles(cellGeometry, *sourceSpeciesHandle, ionizerChoice, *destSpeciesPtr);

                destSpeciesPtr->compactAllHoles();
            }
        };

        template<typename T_SpeciesArg>
        struct SpeciesIonizer
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            using IonizerChoiceList = typename traits::IonizerSetTrait<ResolvedSpecies>::type;

            template<typename T_CellGeometry>
            HOST_INLINE void operator()(T_CellGeometry cellGeometry, uint32_t const currentStep) const
            {
                using usesIonizationFlag = typename FlagPresence<PageType, ionizationModels<>>::type;
                if(usesIonizationFlag::value)
                {
                    meta::IndexSweep<IonizerChoiceList, IonizerSchemeRunner<ResolvedSpecies, boost::mpl::_1>>
                        ionizationPass;
                    ionizationPass(cellGeometry, currentStep);
                }
            }
        };
    }

    namespace simulation
    {
        namespace stage
        {
            void IonizationStage::operator()(uint32_t const step) const
            {
                using acclib::particles::traits::SpeciesByFlag;
                using IonizableSpecies = typename SpeciesByFlag<AllSpeciesList, ionizationModels<>>::type;
                acclib::meta::IndexSweep<IonizableSpecies, particles::SpeciesIonizer<boost::mpl::_1>>
                    ionizationPass;
                ionizationPass(cellSetup, step);
            }
        }
    }
}
