
#pragma once


#include <string>

namespace acclib::exec::detail
{
    template<typename T_Operation>
    struct SharedMemSizedKernel : public T_Operation
    {
        size_t const m_extraSharedBytes;

        SharedMemSizedKernel(T_Operation const& kernel, size_t const& dynSharedMemBytes)
            : T_Operation(kernel)
            , m_extraSharedBytes(dynSharedMemBytes)
        {
        }
    };
}
