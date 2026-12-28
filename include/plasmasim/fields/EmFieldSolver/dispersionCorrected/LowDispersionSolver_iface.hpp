
#pragma once

#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/LowDispersionDifference_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/StaggeredSolver_iface.hpp"
#include "plasmasim/fields/differenceOps/Curl_iface.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace spurFree
            {

                constexpr uint32_t SpurFreeAxis_X = 0;

                constexpr uint32_t SpurFreeAxis_Y = 1;

                constexpr uint32_t SpurFreeAxis_Z = 2;

                template<uint32_t T_spurFreeDirection>
                using ForwardCurl = finiteDiff::CrossDifference<FiniteStencil<T_spurFreeDirection>>;

            }

            template<uint32_t T_spurFreeDir = spurFree::SpurFreeAxis_Y>
            using SpurFree = ::plasmasim::fields::emSchemes::CURLSTEP<spurFree::ForwardCurl<T_spurFreeDir>, yee::BackwardCurl>;


        }
    }
}
