
#pragma once

#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace singlePtcl
            {
                namespace acc
                {
                    template<typename T_TargetAttribute, typename T_SourceAttribute>
                    struct CloneAttribute
                    {
                        template<typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
                        {
                            particle[T_TargetAttribute{}] = particle[T_SourceAttribute{}];
                        }
                    };

                }

                template<typename T_TargetAttribute, typename T_SourceAttribute>
                using CloneAttribute = generic::Free<acc::CloneAttribute<T_TargetAttribute, T_SourceAttribute>>;

            }
        }
    }
}
