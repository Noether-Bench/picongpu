
#pragma once

#include "plasmasim/particles/manipulators/generic/Free.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace generic
            {
                namespace acc
                {
                    struct None
                    {
                        template<typename T_Executor, typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_Executor const&, T_ParticleRef&)
                        {
                        }

                        static constexpr char const* name = "None";
                    };
                }

                using None = Free<acc::None>;

            }
        }
    }
}
