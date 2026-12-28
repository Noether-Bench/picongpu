
#pragma once

#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace singlePtcl
            {
                namespace param
                {
                    struct BulkFlowCfg
                    {
                        static constexpr scalar_64 gamma = 1.021;
                        static constexpr auto flowDirection = vec3_X(-1.0, 0.0, 0.0);
                    };
                }

                namespace acc
                {
                    template<typename T_ParamHolder, typename T_ValueOp>
                    struct BulkFlow;
                }

                template<
                    typename T_ParamHolder = param::BulkFlowCfg,
                    typename T_ValueOp = acclib::math::operation::Add>
                using BulkFlow = generic::Free<acc::BulkFlow<T_ParamHolder, T_ValueOp>>;

            }
        }
    }
}
