
#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"

#include <acclib/filter/Interface.hpp>
#include <acclib/filter/operators/And.hpp>
#include <acclib/functor/Filtered.hpp>
#include <acclib/functor/Interface.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            template<typename T_PairFunctor, typename T_SingleFilter = filter::All>
            using IPairwiseOp = acclib::functor::Filtered<
                acclib::filter::operators::And,
                acclib::filter::Interface<T_SingleFilter, 1u>,
                acclib::functor::Interface<T_PairFunctor, 2u, void>>;

        }
    }
}
