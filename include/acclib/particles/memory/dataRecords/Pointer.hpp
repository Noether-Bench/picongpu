
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item>
    class Pointer
    {
    public:
        using type = T_Item;
        using RawPointerType = type*;
        using ConstRawPointerType = type const*;

        HOST_DEVICE_INLINE Pointer() = default;

        HOST_DEVICE_INLINE Pointer(RawPointerType const initPointer) : ptr(initPointer)
        {
        }

        HOST_DEVICE_INLINE Pointer(Pointer const& other) = default;

        HOST_DEVICE_INLINE Pointer& operator=(Pointer const& other) = default;

        HOST_DEVICE_INLINE type& operator*()
        {
            return *ptr;
        }

        HOST_DEVICE_INLINE const type& operator*() const
        {
            return *ptr;
        }

        HOST_DEVICE_INLINE RawPointerType operator->()
        {
            return ptr;
        }

        HOST_DEVICE_INLINE ConstRawPointerType operator->() const
        {
            return ptr;
        }

        HOST_DEVICE_INLINE bool operator==(Pointer<type> const& other) const
        {
            return ptr == other.ptr;
        }

        HOST_DEVICE_INLINE bool operator!=(Pointer<type> const& other) const
        {
            return ptr != other.ptr;
        }

        HOST_DEVICE_INLINE bool isValid() const
        {
            return ptr != nullptr;
        }

        ACCLIB_ALIGN(ptr, RawPointerType) { nullptr };
    };

}
