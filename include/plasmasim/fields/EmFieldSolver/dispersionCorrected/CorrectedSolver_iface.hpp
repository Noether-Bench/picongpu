
#pragma once

#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/CorrectedDifference_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/differenceOps/Curl_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace ckc
            {
                using BackwardCurl = finiteDiff::CrossDifference<finiteDiff::Backward>;

                using ForwardCurl = finiteDiff::CrossDifference<FiniteStencil>;
            }

            using CKC = CURLSTEP<ckc::ForwardCurl, ckc::BackwardCurl>;

        }
    }
}
