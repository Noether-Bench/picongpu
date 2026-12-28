
#pragma once

#include <acclib/functor/Interface.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace acc
            {
                template<typename T_PairFunctor>
                using IPairwiseOp = acclib::functor::acc::Interface<T_PairFunctor, 2u, void>;
            }

            template<typename T_PairFunctor>
            using IPairwiseOp = acclib::functor::Interface<T_PairFunctor, 2u, void>;

        }
    }
}
