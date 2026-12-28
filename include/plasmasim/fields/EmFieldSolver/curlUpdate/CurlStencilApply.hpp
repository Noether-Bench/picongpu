
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace curlStep
            {
                template<typename T_StencilOperator>
                struct StencilOp
                {
                public:
                    using LowerHalo = typename traits::LowerExtentOf<T_StencilOperator>::type;
                    using UpperHalo = typename traits::UpperExtentOf<T_StencilOperator>::type;

                    template<typename T_SrcView, typename T_DestView>
                    DEVICE_INLINE void operator()(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_SrcView const inputBox,
                        T_DestView outBox);
                };

            }
        }
    }
}
