

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/moduleSystem/IModule.hpp>

namespace plasmasim
{
    using namespace acclib;

    class IMappedPlugin : public IModule
    {
    public:
        virtual void setTilingDescription(TilingDesc* cellSetup) = 0;

        ~IMappedPlugin() override = default;
    };
}
