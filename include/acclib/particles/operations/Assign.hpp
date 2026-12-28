
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace particles
    {
        namespace operations
        {
            namespace detail
            {
                template<typename T_Sink, typename T_Source>
                struct Assign;

            }

            template<typename T_Sink, typename T_Source>
            HOST_DEVICE_INLINE void assign(T_Sink& dest, T_Source const& src)
            {
                detail::Assign<T_Sink, T_Source>()(dest, src);
            }

        }
    }
}
