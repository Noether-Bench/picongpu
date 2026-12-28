
#pragma once

#include "plasmasim/traits/CurlTrait.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_ECurlOp, typename T_BCurlOp>
            class CURLSTEP;

        }
    }

    namespace traits
    {
        template<typename T_ECurlOp, typename T_BCurlOp>
        struct GetECurlOp<fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>>
        {
            using type = T_ECurlOp;
        };

        template<typename T_ECurlOp, typename T_BCurlOp>
        struct GetBCurlOp<fields::emSchemes::CURLSTEP<T_ECurlOp, T_BCurlOp>>
        {
            using type = T_BCurlOp;
        };
    }
}
