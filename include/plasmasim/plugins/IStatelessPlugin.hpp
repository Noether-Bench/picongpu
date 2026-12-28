
#pragma once

#include "plasmasim/plugins/IMappedPlugin.hpp"

namespace plasmasim
{
    class IStatelessPlugin : public IMappedPlugin
    {
    public:
        void restart(uint32_t, std::string const) override
        {
        }

        void checkpoint(uint32_t, std::string const) override
        {
        }

        ~IStatelessPlugin() override = default;
    };
}
