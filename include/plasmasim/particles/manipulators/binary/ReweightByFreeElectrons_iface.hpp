
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace binary
            {
                namespace acc
                {
                    struct ReweightByFreeElectrons
                    {
                        template<typename T_ReceiverParticle, typename T_SourceParticle>
                        DEVICE_INLINE void operator()(T_ReceiverParticle& particleTarget, T_SourceParticle const& particleSource)
                        {
                            scalar_X const protonsPerAtom
                                = plasmasim::traits::AtomicNumberResolver<T_SourceParticle>::type::protonCount;
                            scalar_X const heldElectrons = particleSource[heldElectrons_];
                            scalar_X const liberatedElectrons = protonsPerAtom - heldElectrons;
                            particleTarget[weighting_] *= liberatedElectrons;
                        }
                    };
                }

                using ReweightByFreeElectrons = generic::Free<acc::ReweightByFreeElectrons>;

            }
        }
    }
}
