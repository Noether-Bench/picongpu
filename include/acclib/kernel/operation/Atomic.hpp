
#pragma once

#include "acclib/kernel/atomic.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace kernel
    {
        namespace operation
        {
            template<typename T_AlpakaAtomicKind, typename T_AlpakaLevel = ::alpaka::hierarchy::Grids>
            struct Atomic
            {
                template<typename T_Executor, typename T_Accumulator, typename T_Source>
                HOST_DEVICE_INLINE void operator()(T_Executor const& worker, T_Accumulator& dst, T_Source const& src) const
                {
                    ::alpaka::atomicOp<T_AlpakaAtomicKind>(worker.getAccelerator(), &dst, src, T_AlpakaLevel{});
                }

                template<
                    typename T_Executor,
                    typename T_Item,
                    uint32_t T_spaceDim,
                    typename T_TargetStorage,
                    typename T_SourceStorage>
                HOST_DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    acclib::math::Vector<T_Item, T_spaceDim, T_TargetStorage>& dst,
                    acclib::math::Vector<T_Item, T_spaceDim, T_SourceStorage> const& src) const
                {
                    for(uint32_t i = 0; i < T_spaceDim; ++i)
                        ::alpaka::atomicOp<T_AlpakaAtomicKind>(worker.getAccelerator(), &dst[i], src[i], T_AlpakaLevel{});
                }
            };

        }
    }
}
