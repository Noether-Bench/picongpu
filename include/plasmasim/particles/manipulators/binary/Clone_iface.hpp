
#pragma once

#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"

#include <acclib/particles/operations/Assign.hpp>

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
                    struct Copy
                    {
                        template<typename T_Executor, typename T_TargetParticle, typename T_SourceParticle>
                        HOST_DEVICE_INLINE void operator()(
                            T_Executor const&,
                            T_TargetParticle& particleTarget,
                            T_SourceParticle& particleSource)
                        {
                            particleTarget = particleSource;
                        }
                    };
                }

                using Copy = generic::Free<acc::Copy>;

            }
        }
    }
}
