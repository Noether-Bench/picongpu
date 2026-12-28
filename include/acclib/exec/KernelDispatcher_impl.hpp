
#pragma once


#include "acclib/Environment.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/exec/KernelDispatcher.hpp"
#include "acclib/traits/ComponentCountTrait.hpp"
#include "acclib/types.hpp"

#include <string>
#include <typeinfo>



#if (ACCLIB_SYNC_KERNEL == 1)
#    define ACCLIB_CHECK_KERNEL_MSG(...) ACCLIB_CHECK_ALPAKA_CALL_MSG(__VA_ARGS__)
#else
#    define ACCLIB_CHECK_KERNEL_MSG(...) ;
#endif


namespace acclib::exec::detail
{
    template<typename T_Operation, uint32_t T_spaceDim>
    struct KernelDispatcher
    {
        T_Operation const m_deviceFunctor;
        std::string const m_file;
        size_t const m_line;
        math::Vector<IdxType, T_spaceDim> const m_gridShape;
        math::Vector<IdxType, T_spaceDim> const m_blockShape;

        template<typename T_GridShape, typename T_BlockExtent>
        HOST_INLINE KernelDispatcher(
            T_Operation const& kernel,
            std::string const& file,
            size_t const line,
            T_GridShape const& gridShape,
            T_BlockExtent const& blockExtent)
            : m_deviceFunctor(kernel)
            , m_file(file)
            , m_line(line)
            , m_gridShape(gridShape)
            , m_blockShape(blockExtent)
        {
        }

        template<typename... T_Args>
        HOST_INLINE void operator()(T_Args&&... args) const
        {
            std::string const kernelName = typeid(m_deviceFunctor).name();
            std::string const launchSiteTag = kernelName + std::string(" [") + m_file + std::string(":")
                                           + std::to_string(m_line) + std::string(" ]");

            ACCLIB_CHECK_KERNEL_MSG(
                alpaka::wait(manager::Device<AcceleratorDevice>::get().current());
                , std::string("Crash before kernel call ") + launchSiteTag);

            acclib::TaskKernel* taskKernel = acclib::Environment<>::get().Factory().createTaskKernel(kernelName);

            auto gridShape = m_gridShape.toKernelIndexVec();
            auto blockExtent = m_blockShape.toKernelIndexVec();
            auto elemExtent = math::Vector<IdxType, T_spaceDim>::create(1).toKernelIndexVec();
            auto workDiv
                = ::alpaka::WorkDivMembers<::alpaka::DimInt<T_spaceDim>, IdxType>(gridShape, blockExtent, elemExtent);

            auto const launchTask
                = ::alpaka::createTaskKernel<Acc<T_spaceDim>>(workDiv, m_deviceFunctor, std::forward<T_Args>(args)...);

            auto queue = taskKernel->getBackendQueue();

            ::alpaka::enqueue(queue, launchTask);

            ACCLIB_CHECK_KERNEL_MSG(
                alpaka::wait(manager::Device<AcceleratorDevice>::get().current());
                , std::string("Crash after kernel launch ") + launchSiteTag);
            taskKernel->armChecks();
            ACCLIB_CHECK_KERNEL_MSG(
                alpaka::wait(manager::Device<AcceleratorDevice>::get().current());
                , std::string("Crash after kernel activation") + launchSiteTag);
        }
    };

}
