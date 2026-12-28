
#pragma once

#ifndef ALPAKA_DISABLE_VENDOR_RNG
#    include "acclib/algorithms/math.hpp"
#    include "acclib/random/distributions/Normal.hpp"
#    include "acclib/random/distributions/Uniform.hpp"
#    include "acclib/random/distributions/GaussianPairSampler.hpp"
#    include "acclib/random/engines/MultipleRecursive.hpp"
#    include "acclib/random/engines/WeylXor.hpp"
#    include "acclib/types.hpp"

#    include <type_traits>

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
#    if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)
                template<typename T_Backend>
                struct Normal<double, methods::WeylXorMethod<T_Backend>, void> : public GaussianPairSampler<double, methods::WeylXorMethod<T_Backend>>
                {
                };

                template<typename T_Backend>
                struct Normal<double, methods::MultipleRecursiveMethod<T_Backend>, void>
                    : public GaussianPairSampler<double, methods::MultipleRecursiveMethod<T_Backend>>
                {
                };
#    endif
            }
        }
    }
}
#endif
