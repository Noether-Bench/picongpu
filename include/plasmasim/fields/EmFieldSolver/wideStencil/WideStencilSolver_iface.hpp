
#pragma once

#include "plasmasim/fields/EmFieldSolver/wideStencil/WideDifference_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/differenceOps/Curl_iface.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace highOrder
            {
                template<uint32_t T_stencilWidth>
                using ForwardCurl = finiteDiff::CrossDifference<Forward<T_stencilWidth>>;

                template<uint32_t T_stencilWidth>
                using BackwardCurl = finiteDiff::CrossDifference<Backward<T_stencilWidth>>;

            }

            template<uint32_t T_stencilWidth>
            using HighOrderFDTD
                = ::plasmasim::fields::emSchemes::CURLSTEP<highOrder::ForwardCurl<T_stencilWidth>, highOrder::BackwardCurl<T_stencilWidth>>;


        }
    }
}
