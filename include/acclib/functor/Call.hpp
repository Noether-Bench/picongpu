
#pragma once

#include "acclib/types.hpp"

#include <boost/mpl/placeholders.hpp>

#include <cstdint>

namespace acclib
{
    namespace functor
    {
        template<typename T_Callable = boost::mpl::_1>
        struct Call
        {
            using Functor = T_Callable;

            HOST_INLINE void operator()(uint32_t const currentStep)
            {
                Functor()(currentStep);
            }
        };

    }
}
