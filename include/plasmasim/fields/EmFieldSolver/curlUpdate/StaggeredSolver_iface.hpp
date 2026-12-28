
#pragma once

#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/differenceOps/Curl_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceOp_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace yee
            {
                using BackwardCurl = finiteDiff::CrossDifference<finiteDiff::Backward>;

                using ForwardCurl = finiteDiff::CrossDifference<finiteDiff::Forward>;
            }

            using Yee = CURLSTEP<yee::ForwardCurl, yee::BackwardCurl>;

        }
    }
}
