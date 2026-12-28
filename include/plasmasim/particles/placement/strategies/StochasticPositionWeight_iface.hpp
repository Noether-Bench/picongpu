
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

#include <acclib/random/distributions/Uniform.hpp>

#include <boost/mpl/integral_c.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct StochasticPositionWeightImpl;

            }

            template<typename T_ParamHolder>
            using StochasticPositionWeightImpl = generic::RandomizedFunctor<
                acc::StochasticPositionWeightImpl<T_ParamHolder>,
                acclib::random::distributions::Uniform<scalar_X>>;
        }
    }
}
