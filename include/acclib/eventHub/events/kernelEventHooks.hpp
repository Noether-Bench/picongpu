
#pragma once


#include "acclib/Environment.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/exec/KernelDispatcher.hpp"
#include "acclib/exec/SharedMemSizedKernel.hpp"
#include "acclib/traits/ComponentCountTrait.hpp"
#include "acclib/types.hpp"

#include <string>

namespace acclib::exec
{
    namespace detail
    {
        template<typename T, typename T_EnableCheck = void>
        struct DimOfVector
        {
            static constexpr uint32_t dim = T::dim;
        };

        template<typename T>
        struct DimOfVector<T, std::enable_if_t<std::is_integral_v<T>>>
        {
            static constexpr uint32_t dim = 1;
        };

        template<typename T_LaunchFunctor>
        struct KernelCallSite
        {
            T_LaunchFunctor const m_kernelBody;
            std::string const m_file;
            size_t const m_line;

            HOST_INLINE KernelCallSite(
                T_LaunchFunctor const& kernelBody,
                std::string const& file = std::string(),
                size_t const line = 0)
                : m_kernelBody(kernelBody)
                , m_file(file)
                , m_line(line)
            {
            }

            template<typename T_GridShape, typename T_BlockExtent>
            HOST_INLINE auto operator()(T_GridShape const& gridShape, T_BlockExtent const& blockExtent) const
                -> KernelDispatcher<T_LaunchFunctor, DimOfVector<T_GridShape>::dim>;

            template<typename T_GridShape, typename T_BlockExtent>
            HOST_INLINE auto operator()(
                T_GridShape const& gridShape,
                T_BlockExtent const& blockExtent,
                size_t const sharedScratchBytes) const
                -> KernelDispatcher<SharedMemSizedKernel<T_LaunchFunctor>, DimOfVector<T_GridShape>::dim>;
        };
    }

    template<typename T_LaunchFunctor>
    auto kernel(T_LaunchFunctor const& kernelBody, std::string const& file = std::string(), size_t const line = 0)
        -> detail::KernelCallSite<T_LaunchFunctor>
    {
        return detail::KernelCallSite<T_LaunchFunctor>(kernelBody, file, line);
    }
}

namespace alpaka
{
    namespace trait
    {
        template<typename T_UserBody, typename T_Backend>
        struct BlockSharedMemDynSizeBytes<::acclib::exec::detail::SharedMemSizedKernel<T_UserBody>, T_Backend>
        {
            template<typename... TArgs>
            ALPAKA_FN_HOST_ACC static auto getBlockSharedMemDynSizeBytes(
                ::acclib::exec::detail::SharedMemSizedKernel<T_UserBody> const& userBody,
                TArgs&&...) -> ::alpaka::Idx<T_Backend>
            {
                return userBody.m_extraSharedBytes;
            }
        };
    }
}

#define ACCLIB_KERNEL(...) ::acclib::exec::kernel(__VA_ARGS__, __FILE__, static_cast<size_t>(__LINE__))


#include "acclib/eventHub/events/kernelLaunch_impl.hpp"
#include "acclib/exec/KernelDispatcher_impl.hpp"
