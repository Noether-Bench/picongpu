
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
                    struct ReweightByProtons
                    {
                        template<typename T_ReceiverParticle, typename T_SourceParticle>
                        HOST_DEVICE_INLINE void operator()(T_ReceiverParticle& particleTarget, T_SourceParticle const&)
                        {
                            scalar_X const protonsPerAtom
                                = plasmasim::traits::AtomicNumberResolver<T_SourceParticle>::type::protonCount;
                            particleTarget[weighting_] *= protonsPerAtom;
                        }
                    };
                }

                using ReweightByProtons = generic::Free<acc::ReweightByProtons>;

            }
        }
    }
}
