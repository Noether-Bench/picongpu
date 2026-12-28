
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace traits
    {
        template<uint32_t T_spaceDim>
        struct ExchangeCount;

        template<>
        struct ExchangeCount<AXES1>
        {
            static constexpr uint32_t value = NEG_X + POS_X;
        };

        template<>
        struct ExchangeCount<AXES2>
        {
            static constexpr uint32_t value = TOP + Y_GROUP_START;
        };

        template<>
        struct ExchangeCount<AXES3>
        {
            static constexpr uint32_t value = Z_GROUP_START + X_GROUP_START;
        };

    }

}
