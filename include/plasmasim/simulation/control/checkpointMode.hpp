
#pragma once

#include <acclib/runControl/CheckpointControl.hpp>

namespace plasmasim
{

    static constexpr acclib::runControl::CheckpointSupport checkpointAvailable =
#if (ENABLE_PARTICLE_MESH_DATA == 1)
        acclib::runControl::CheckpointSupport::ACTIVE;
#else
        acclib::runControl::CheckpointSupport::DISABLED;
#endif
}
