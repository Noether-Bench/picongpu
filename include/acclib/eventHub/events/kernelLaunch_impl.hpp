
#pragma once


#include "acclib/eventHub/events/kernelEventHooks.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib::exec::detail
{
    template<typename T_LaunchFunctor>
    template<typename T_GridShape, typename T_BlockExtent>
    HOST_INLINE auto KernelCallSite<T_LaunchFunctor>::operator()(
        T_GridShape const& gridShape,
        T_BlockExtent const& blockExtent,
        size_t const sharedScratchBytes) const
        -> KernelDispatcher<SharedMemSizedKernel<T_LaunchFunctor>, DimOfVector<T_GridShape>::dim>
    {
        return {
            SharedMemSizedKernel<T_LaunchFunctor>(m_kernelBody, sharedScratchBytes),
            m_file,
            m_line,
            gridShape,
            blockExtent};
    }

    template<typename T_LaunchFunctor>
    template<typename T_GridShape, typename T_BlockExtent>
    HOST_INLINE auto KernelCallSite<T_LaunchFunctor>::operator()(
        T_GridShape const& gridShape,
        T_BlockExtent const& blockExtent) const -> KernelDispatcher<T_LaunchFunctor, DimOfVector<T_GridShape>::dim>
    {
        return {m_kernelBody, m_file, m_line, gridShape, blockExtent};
    }

}
