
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
                    struct Derive
                    {
                        IdCounter m_idSource;

                        Derive(uint32_t, IdCounter uniqueIdSource) : m_idSource(uniqueIdSource)
                        {
                        }

                        template<typename T_Executor, typename T_TargetParticle, typename T_SourceParticle>
                        HOST_DEVICE_INLINE void operator()(
                            T_Executor const& worker,
                            T_TargetParticle& particleTarget,
                            T_SourceParticle& particleSource)
                        {
                            particleTarget.derive(worker, m_idSource, particleSource);
                        }
                    };
                }

                using Derive = generic::Free<acc::Derive>;

            }
        }
    }
}
