
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/plugins/multi/IVariantFactory.hpp"

#    include <memory>

namespace plasmasim
{
    namespace openPMD
    {
        std::shared_ptr<plugins::multi::IVariantFactory> makeWriterHelp();
    }
}

#endif
