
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
        namespace filter
        {
            template<typename T_SingleFilter>
            using OneInputInterface = acclib::filter::Interface<T_SingleFilter, 1u>;

        }
    }
}
