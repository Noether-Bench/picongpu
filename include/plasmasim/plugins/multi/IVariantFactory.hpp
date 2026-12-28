
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/multi/IVariant.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace multi
        {
            struct IVariantFactory
            {
                virtual std::shared_ptr<IVariant> create(
                    std::shared_ptr<IVariantFactory>& help,
                    size_t const id,
                    TilingDesc* cellSetup)
                    = 0;

                virtual void declareOptions(
                    boost::program_options::options_description& desc,
                    std::string const& parentPrefix = std::string{})
                    = 0;

                virtual void expandOptions(
                    boost::program_options::options_description& desc,
                    std::string const& parentPrefix = std::string{})
                    = 0;

                virtual void checkOptionValues() = 0;

                virtual size_t countInstances() const = 0;

                virtual std::string getDescription() const = 0;

                virtual std::string getName() const = 0;
            };

        }
    }
}
