

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"

#include <cstdint>

namespace plasmasim::particles::manipulators::singlePtcl
{
    namespace acc
    {

        template<uint8_t T_chargeLevel>
        struct IonChargeSetter;

    }


    template<uint8_t T_chargeLevel>
    using IonChargeSetter = generic::Free<acc::IonChargeSetter<T_chargeLevel>>;

}
