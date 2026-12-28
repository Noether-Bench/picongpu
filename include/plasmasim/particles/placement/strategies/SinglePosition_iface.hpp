
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/generic/Free_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct SinglePositionImpl;

            }

            template<typename T_ParamHolder>
            using SinglePositionImpl = generic::Free<acc::SinglePositionImpl<T_ParamHolder>>;

        }
    }
}
