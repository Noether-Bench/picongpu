
#pragma once

#include "plasmasim/fields/differenceOps/Curl_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceOp_iface.hpp"
#include "plasmasim/traits/CurlTrait.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            class None;

        }
    }

    namespace traits
    {
        template<>
        struct GetECurlOp<fields::emSchemes::None>
        {
            using type = fields::finiteDiff::CrossDifference<fields::finiteDiff::Zero>;
        };

        template<>
        struct GetBCurlOp<fields::emSchemes::None>
        {
            using type = fields::finiteDiff::CrossDifference<fields::finiteDiff::Zero>;
        };
    }

}
