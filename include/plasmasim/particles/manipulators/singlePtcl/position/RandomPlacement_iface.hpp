
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/random/distributions/Uniform.hpp>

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
                    struct ScatterInCell
                    {
                        template<typename T_RandomGenerator, typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_RandomGenerator& rng, T_ParticleRef& particle)
                        {
                            vecD_X scratchPos;

                            for(uint32_t d = 0; d < spatialDims; ++d)
                                scratchPos[d] = rng();

                            particle[position_] = scratchPos;
                        }
                    };

                }

                using ScatterInCell
                    = generic::RandomizedFunctor<acc::ScatterInCell, acclib::random::distributions::Uniform<scalar_X>>;
            }
        }
    }
}
