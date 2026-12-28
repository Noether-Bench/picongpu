
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/multi/IVariantFactory.hpp"
#include "plasmasim/plugins/multi/IVariant.hpp"

#include <list>
#include <stdexcept>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace multi
        {
            template<typename T_Variant>
            class Master : public IMappedPlugin
            {
            public:
                using Instance = T_Variant;
                using VariantList = std::list<std::shared_ptr<IVariant>>;
                VariantList variantList;

                std::shared_ptr<IVariantFactory> variantFactory;

                TilingDesc* m_cellLayout = nullptr;

                Master() : variantFactory(Instance::buildHelp())
                {
                    Environment<>::get().ModuleConnector().registerModule(this);
                }

                ~Master() override = default;

                std::string pluginDisplayName() const override
                {
                    return variantFactory->getName() + ": " + variantFactory->getDescription();
                }

                void pluginDeclareOptions(boost::program_options::options_description& desc) override
                {
                    variantFactory->declareOptions(desc);
                }

                void setTilingDescription(TilingDesc* cellSetup) override
                {
                    m_cellLayout = cellSetup;
                }

                void restart(uint32_t restartIteration, std::string const resumeFolder) override
                {
                    for(auto& instance : variantList)
                        instance->restart(restartIteration, resumeFolder);
                }

                void onParticleExit(std::string const& leavingSpecies, int32_t const direction) override
                {
                    for(auto& instance : variantList)
                        instance->onParticleExit(leavingSpecies, direction);
                }

                void checkpoint(uint32_t currentStep, std::string const checkpointFolder) override
                {
                    for(auto& instance : variantList)
                        instance->checkpoint(currentStep, checkpointFolder);
                }

            private:
                void pluginSetup() override
                {
                    size_t const numPluginInstances = variantFactory->countInstances();
                    if(numPluginInstances > 0u)
                        variantFactory->checkOptionValues();
                    for(size_t i = 0; i < numPluginInstances; ++i)
                    {
                        auto& instance
                            = variantList.emplace_back(variantFactory->create(variantFactory, i, m_cellLayout));
                        instance->setupInstance(IVariant::RegularVariant{});
                    }
                }

                void pluginRelease() override
                {
                    variantList.clear();
                }

                void notify(uint32_t currentStep) override
                {
                }
            };

        }
    }

    namespace particles
    {
        namespace traits
        {
            template<typename T_ParticleGroup, typename T_Variant>
            struct SpeciesSuitableForSolver<T_ParticleGroup, plugins::multi::Master<T_Variant>>
            {
                using type = typename SpeciesSuitableForSolver<T_ParticleGroup, T_Variant>::type;
            };
        }
    }
}
