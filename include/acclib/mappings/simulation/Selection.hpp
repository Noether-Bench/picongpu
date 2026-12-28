
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/types.hpp"

#include <sstream>

namespace acclib
{
    template<unsigned DIM>
    class Selection
    {
    public:
        HOST_DEVICE_INLINE Selection(void)
        {
            for(uint32_t i = 0; i < DIM; ++i)
            {
                size[i] = 0;
                offset[i] = 0;
            }
        }

        HOST_DEVICE_INLINE constexpr Selection(Selection const&) = default;
        HOST_DEVICE_INLINE constexpr Selection& operator=(Selection const&) = default;

        HOST_DEVICE_INLINE Selection(NdVector<DIM> size) : size(size)
        {
            for(uint32_t i = 0; i < DIM; ++i)
            {
                offset[i] = 0;
            }
        }

        HOST_DEVICE_INLINE Selection(NdVector<DIM> size, NdVector<DIM> offset) : size(size), offset(offset)
        {
        }

        HOST_INLINE const std::string toString(void) const
        {
            std::stringstream str;
            str << "{ size = " << size.toString() << " offset = " << offset.toString() << " }";
            return str.str();
        }

        NdVector<DIM> size;

        NdVector<DIM> offset;
    };

}
