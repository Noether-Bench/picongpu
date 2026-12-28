
#pragma once

#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace currentDeposit
    {
        namespace cellstatus
        {
            enum class Status
            {
                EXITS_CELL = 1,
                STARTS_IN_ASSIGN_CELL = 2,
                ENDS_IN_ASSIGN_CELL = 4
            };

            DEVICE_INLINE void set(int& statusWord, Status const status, bool condition)
            {
                statusWord |= condition ? static_cast<int>(status) : 0;
            }

            DEVICE_INLINE int sampleField(int statusWord, Status status)
            {
                return (statusWord & static_cast<int>(status));
            }

            DEVICE_INLINE bool test(int statusWord, Status status)
            {
                return sampleField(statusWord, status) != 0;
            }

        };

    }
}
