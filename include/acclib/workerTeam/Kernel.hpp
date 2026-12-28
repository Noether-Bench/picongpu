
#pragma once


#include "acclib/eventHub/events/kernelEventHooks.hpp"
#include "acclib/exec/KernelDispatcher.hpp"
#include "acclib/exec/SharedMemSizedKernel.hpp"
#include "acclib/workerTeam/LockstepBlockSpec.hpp"
#include "acclib/workerTeam/Worker.hpp"
#include "acclib/types.hpp"

namespace acclib::workerTeam
{
    namespace exec
    {
        namespace detail
        {
            template<typename T_Operation, typename T_LockstepBlockSpec>
            struct BlockBoundKernel : private T_Operation
            {
                BlockBoundKernel(T_Operation const& kernel) : T_Operation(kernel)
                {
                }

                template<typename T_Backend, typename... T_Args>
                HOST_DEVICE_INLINE void operator()(T_Backend const& acc, T_Args&&... args) const
                {
                    auto const worker = workerTeam::detail::BlockLayoutAssume1D::acquireWorker<T_LockstepBlockSpec>(acc);
                    T_Operation::template operator()(worker, std::forward<T_Args>(args)...);
                }
            };

            template<typename T_WrappedCallable>
            struct KernelCallSite
            {
                template<typename T_LockstepBlockSpec>
                using LaunchableFunctor = detail::BlockBoundKernel<T_WrappedCallable, T_LockstepBlockSpec>;

                T_WrappedCallable const m_KernelBody;
                std::string const m_file;
                size_t const m_line;

                HOST_INLINE KernelCallSite(
                    T_WrappedCallable const& kernelBody,
                    std::string const& file = std::string(),
                    size_t const line = 0)
                    : m_KernelBody(kernelBody)
                    , m_file(file)
                    , m_line(line)
                {
                }

                template<uint32_t T_blockSize, typename T_GridShape>
                HOST_INLINE auto config(T_GridShape const& gridSize) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == false,
                        "You are not allowed to overwrite the block size defined by the kernel!");
                    auto launchCfg = workerTeam::makeBlockLayout<T_blockSize>();
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;
                    auto blockExtent = NdVector<dim>::create(1);
                    blockExtent.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<LaunchableFunctor<BlockLaunchConfig>, dim>{
                        m_KernelBody,
                        m_file,
                        m_line,
                        gridSize,
                        blockExtent};
                }

                template<typename T_GridShape>
                HOST_INLINE auto config(T_GridShape const& gridSize) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == true,
                        "Kernel must define the type BlockDomainSizeND or the value blockDomainSize!");
                    auto launchCfg = workerTeam::makeBlockLayout(m_KernelBody);
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;
                    auto threadsPerBlockND = NdVector<dim>::create(1);
                    threadsPerBlockND.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<LaunchableFunctor<BlockLaunchConfig>, dim>{
                        m_KernelBody,
                        m_file,
                        m_line,
                        gridSize,
                        threadsPerBlockND};
                }

                template<typename T_GridShape, typename T_BlockShapeConcept>
                HOST_INLINE auto config(T_GridShape const& gridSize, T_BlockShapeConcept const& blockSizeSpec) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == false,
                        "You are not allowed to overwrite the block size defined by the kernel!");
                    auto launchCfg = workerTeam::makeBlockLayout(blockSizeSpec);
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;

                    auto blockExtent = NdVector<dim>::create(1);
                    blockExtent.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<LaunchableFunctor<BlockLaunchConfig>, dim>{
                        m_KernelBody,
                        m_file,
                        m_line,
                        gridSize,
                        blockExtent};
                }

                template<uint32_t T_blockSize, typename T_GridShape>
                HOST_INLINE auto configSharedMem(T_GridShape const& gridSize, size_t const sharedScratchBytes) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == false,
                        "You are not allowed to overwrite the block size defined by the kernel!");
                    auto launchCfg = workerTeam::makeBlockLayout<T_blockSize>();
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;
                    auto blockExtent = NdVector<dim>::create(1);
                    blockExtent.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>,
                        dim>{
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>(
                            m_KernelBody,
                            sharedScratchBytes),
                        m_file,
                        m_line,
                        gridSize,
                        blockExtent};
                }

                template<typename T_GridShape>
                HOST_INLINE auto configSharedMem(T_GridShape const& gridSize, size_t const sharedScratchBytes) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == true,
                        "Kernel must define the type BlockDomainSizeND or the value blockDomainSize!");
                    auto launchCfg = workerTeam::makeBlockLayout(m_KernelBody);
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;
                    auto blockExtent = NdVector<dim>::create(1);
                    blockExtent.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>,
                        dim>{
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>(
                            m_KernelBody,
                            sharedScratchBytes),
                        m_file,
                        m_line,
                        gridSize,
                        blockExtent};
                }

                template<typename T_GridShape, typename T_BlockShapeConcept>
                HOST_INLINE auto configSharedMem(
                    T_GridShape const& gridSize,
                    T_BlockShapeConcept const& blockSizeSpec,
                    size_t const sharedScratchBytes) const
                {
                    static_assert(
                        workerTeam::traits::hasBlockLayout_v<T_WrappedCallable> == false,
                        "You are not allowed to overwrite the block size defined by the kernel!");
                    auto launchCfg = workerTeam::makeBlockLayout(blockSizeSpec);
                    using BlockLaunchConfig = decltype(launchCfg);
                    constexpr uint32_t dim = acclib::exec::detail::DimOfVector<T_GridShape>::dim;

                    auto blockExtent = NdVector<dim>::create(1);
                    blockExtent.x() = BlockLaunchConfig::numWorkers();
                    return acclib::exec::detail::KernelDispatcher<
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>,
                        dim>{
                        acclib::exec::detail::SharedMemSizedKernel<LaunchableFunctor<BlockLaunchConfig>>(
                            m_KernelBody,
                            sharedScratchBytes),
                        m_file,
                        m_line,
                        gridSize,
                        blockExtent};
                }

            };
        }

        template<typename T_LaunchFunctor>
        inline auto kernel(
            T_LaunchFunctor const& kernelBody,
            std::string const& file = std::string(),
            size_t const line = 0) -> detail::KernelCallSite<T_LaunchFunctor>
        {
            return detail::KernelCallSite<T_LaunchFunctor>(kernelBody, file, line);
        }


    }
}

#define ACCLIB_LOCKSTEP_KERNEL(...)                                                                                    \
    ::acclib::workerTeam::exec::kernel(__VA_ARGS__, __FILE__, static_cast<size_t>(__LINE__))
