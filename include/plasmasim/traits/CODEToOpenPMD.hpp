
#pragma once


#include "plasmasim/traits/Unit.hpp"
#include "plasmasim/traits/UnitDimension.hpp"

#include <acclib/types.hpp>

#include <string>
#include <vector>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_TagKey>
        struct FileRecordName;

        template<typename T_TagKey>
        struct FileRecordUnit;

        template<typename T_TagKey>
        struct FileRecordUnitDimension;

    }
}

#include "CODEToOpenPMD_impl.hpp"
