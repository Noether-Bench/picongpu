
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"

#include <acclib/assert.hpp>

#include <cstdint>

namespace plasmasim::particles::ionizerModels
{
    struct BoundElectronSetter
    {
        template<typename T_IonParticle>
        DEVICE_INLINE void operator()(T_IonParticle& ion, scalar_X orbitalElectronCount)
        {
            ACCLIB_DEVICE_ASSERT_MSG(orbitalElectronCount >= 0._X, "Number of bound electronSpecies must be >= 0");
            ACCLIB_DEVICE_ASSERT_MSG(
                orbitalElectronCount <= plasmasim::traits::AtomicNumberResolver<T_IonParticle>::type::protonCount,
                "Number of bound electronSpecies must be <= protonCount species");

            ion[heldElectrons_] = orbitalElectronCount;
        }
    };
}
