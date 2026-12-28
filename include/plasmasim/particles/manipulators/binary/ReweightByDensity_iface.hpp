
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"
#include "plasmasim/particles/traits/DensityScaleTrait.hpp"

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
                    struct ReweightByDensity
                    {
                        template<typename T_ReceiverParticle, typename T_SourceParticle>
                        HOST_DEVICE_INLINE void operator()(T_ReceiverParticle& particleReceiver, T_SourceParticle const&)
                        {
                            scalar_X const densityRatioReceiver
                                = plasmasim::traits::DensityScaleTrait<T_ReceiverParticle>::type::sampleField();
                            scalar_X const densityRatioSource
                                = plasmasim::traits::DensityScaleTrait<T_SourceParticle>::type::sampleField();

                            particleReceiver[weighting_] *= densityRatioReceiver / densityRatioSource;
                        }
                    };

                }

                using ReweightByDensity = generic::Free<acc::ReweightByDensity>;

            }
        }
    }
}
