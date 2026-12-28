
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/creation/spawn_kernel.hpp"

#include <acclib/workerTeam/workerTeam.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace creation
        {
            HOST_INLINE auto particleIdCounter()
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                return dc.get<IdAllocator>("nextJobId")->getDeviceCounter();
            }

            template<
                typename T_CellGeometry,
                typename T_FromSpecies,
                typename T_ParticleSpawner,
                typename T_ToSpecies>
            void spawnParticles(
                T_CellGeometry cellGeometry,
                T_FromSpecies& fromSpecies,
                T_ParticleSpawner particleSpawner,
                T_ToSpecies& toSpecies)
            {
                auto const tiler = makeAreaTiler<acclib::type::INNER + acclib::type::OUTER>(cellGeometry);

                ACCLIB_LOCKSTEP_KERNEL(SpawnParticlesKernel{})
                    .config(tiler.launchGridExtent(), fromSpecies)(
                        tiler,
                        fromSpecies.getDevicePtclBox(),
                        particleSpawner,
                        particleIdCounter(),
                        toSpecies.getDevicePtclBox());

                toSpecies.compactAllHoles();
            }

        }
    }
}
