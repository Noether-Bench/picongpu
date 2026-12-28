

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/OriginAwareFunctor_iface.hpp"

namespace plasmasim::particles::manipulators::singlePtcl
{
    namespace acc
    {
        template<typename T_ThinningParam>
        struct ThinMacroParticlesPerTileCell;
    }

    template<typename T_ThinningParam>
    using ThinMacroParticlesPerTileCell
        = OriginAwareFunctor<acc::ThinMacroParticlesPerTileCell<T_ThinningParam>>;

}
