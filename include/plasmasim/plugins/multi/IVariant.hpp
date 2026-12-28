
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/moduleSystem/ITriggerable.hpp>

#include <memory>
#include <variant>

namespace plasmasim
{
    namespace plugins
    {
        namespace multi
        {
            struct IVariantFactory;

            struct IVariant : public acclib::ITriggerable
            {
                struct RegularVariant
                {
                };

                struct CheckpointVariant
                {
                    std::string filename;
                    std::string directory;
                };

                using VariantKind = std::variant<RegularVariant, CheckpointVariant>;

                static std::shared_ptr<IVariantFactory> buildHelp();

                virtual void setupInstance(VariantKind)
                {
                }

                virtual void restart(uint32_t restartIteration, std::string const& resumeFolder) = 0;

                virtual void checkpoint(uint32_t currentStep, std::string const& checkpointFolder) = 0;

                virtual void onParticleExit(std::string const& leavingSpecies, int32_t const direction)
                {
                }
            };

        }
    }
}
