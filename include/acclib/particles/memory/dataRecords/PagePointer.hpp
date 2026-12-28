
#pragma once

#include "acclib/particles/memory/dataRecords/Pointer.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item>
    class PagePointer : public Pointer<T_Item>
    {
    private:
        using Base = Pointer<T_Item>;

    public:
        using type = typename Base::type;
        using RawPointerType = typename Base::RawPointerType;

        HOST_DEVICE_INLINE PagePointer() : Base()
        {
        }

        HOST_DEVICE_INLINE PagePointer(RawPointerType const initPointer) : Base(initPointer)
        {
        }

        HOST_DEVICE_INLINE PagePointer(Base const& other) : Base(other)
        {
        }

        HOST_DEVICE_INLINE PagePointer(PagePointer const& other) : Base(other)
        {
        }

        HOST_DEVICE_INLINE PagePointer& operator=(PagePointer const& other)
        {
            Base::operator=(other);
            return *this;
        }

        HOST_DEVICE_INLINE typename type::ParticleRef operator[](uint32_t const idx)
        {
            return (*Base::ptr)[idx];
        }

        HOST_DEVICE_INLINE const typename type::ParticleRef operator[](uint32_t const idx) const
        {
            return (*Base::ptr)[idx];
        }
    };

}
