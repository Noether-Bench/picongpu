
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
                struct StochasticImpl;

            }

            template<typename T_ParamHolder>
            using StochasticImpl
                = generic::RandomizedFunctor<acc::StochasticImpl<T_ParamHolder>, acclib::random::distributions::Uniform<scalar_X>>;
        }
    }
}
