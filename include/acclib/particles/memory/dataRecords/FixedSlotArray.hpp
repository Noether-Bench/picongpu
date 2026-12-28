
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_Item, typename T_size>
    class FixedSlotArray
    {
    public:
        static constexpr uint32_t size = T_size::value;
        using Type = T_Item;

    private:
        Type data[size];

    public:
        HOST_DEVICE_INLINE
        Type& operator[](int const idx)
        {
            return data[idx];
        }

        HOST_DEVICE_INLINE
        Type const& operator[](int const idx) const
        {
            return data[idx];
        }
    };

}
