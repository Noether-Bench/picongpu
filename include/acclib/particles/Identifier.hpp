
#pragma once

#include "acclib/identifier/alias.hpp"
#include "acclib/identifier/value_slot.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    value_slot(cellLocalId_t, cellInTile, 0);

    value_slot(uint8_t, multiplicityTag, 0);

}
