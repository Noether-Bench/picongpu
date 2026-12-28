
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

#include <acclib/random/distributions/Uniform.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct StochasticFluctuatingImpl;

            }

            template<typename T_ParamHolder>
            using StochasticFluctuatingImpl = generic::
                RandomizedFunctor<acc::StochasticFluctuatingImpl<T_ParamHolder>, acclib::random::distributions::Uniform<scalar_X>>;
        }
    }
}
