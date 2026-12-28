
#pragma once

#include "plasmasim/plugins/IStatelessPlugin.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"

#include <acclib/mappings/kernel/TilingDescription.hpp>

#include <memory>
#include <vector>

namespace plasmasim
{
    class PluginHub : public IStatelessPlugin
    {
    private:
        std::vector<std::shared_ptr<IMappedPlugin>> plugins;

        virtual void init()
        {
            auto const pluginCreators = PluginCatalog::get().getPluginCreators();
            plugins.reserve(pluginCreators.size());
            for(auto const& pluginCreator : pluginCreators)
            {
                plugins.emplace_back(pluginCreator->instantiatePlugin());
            }
        }

    public:
        PluginHub()
        {
            init();
        }

        ~PluginHub() override = default;

        void setTilingDescription(TilingDesc* cellSetup) override
        {
            ACCLIB_ASSERT(cellSetup != nullptr);

            for(auto plugin : plugins)
            {
                plugin->setTilingDescription(cellSetup);
            }
        }

        void pluginDeclareOptions(po::options_description&) override
        {
        }

        std::string pluginDisplayName() const override
        {
            return "PluginHub";
        }

        void notify(uint32_t) override
        {
        }

        void pluginRelease() override
        {
            plugins.clear();
        }
    };

}
