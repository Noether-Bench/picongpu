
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
                struct LatticeImpl;

            }

            template<typename T_ParamHolder>
            using LatticeImpl = generic::Free<acc::LatticeImpl<T_ParamHolder>>;

        }
    }
}
