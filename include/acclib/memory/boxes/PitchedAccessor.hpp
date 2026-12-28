

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/math/vector/Vector.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item, uint32_t T_spaceDim>
    struct PitchedAccessor
    {
        static constexpr std::uint32_t Dim = T_spaceDim;
        using ValueType = T_Item;
        using ValueRef = ValueType&;

        HOST_DEVICE_INLINE ValueRef operator*()
        {
            return *this->m_ptr;
        }

        HOST_DEVICE_INLINE ValueType const* dataPointer() const
        {
            return this->m_ptr;
        }

        HOST_DEVICE_INLINE ValueType* dataPointer()
        {
            return this->m_ptr;
        }


        PitchedAccessor() = default;

        template<typename T_IndexType>
        HOST_DEVICE_INLINE PitchedAccessor(ValueType* pointer, math::Vector<T_IndexType, T_spaceDim> const& pitchBytes)
            : m_ptr(pointer)
            , m_stride(pitchBytes.template shrink<T_spaceDim - 1u>(1u))
        {
        }

        PitchedAccessor(PitchedAccessor const&) = default;

        template<typename T_IndexType>
        HOST_DEVICE_INLINE ValueType const& operator[](math::Vector<T_IndexType, T_spaceDim> const& idx) const
        {
            return *ptr(idx);
        }

        template<typename T_IndexType>
        HOST_DEVICE_INLINE ValueRef operator[](math::Vector<T_IndexType, T_spaceDim> const& idx)
        {
            return *const_cast<ValueType*>(ptr(idx));
        }


    protected:
        template<typename T_IndexType>
        HOST_DEVICE_INLINE ValueType const* ptr(math::Vector<T_IndexType, T_spaceDim> const& idx) const
        {
            size_t offset = sizeof(ValueType) * idx.x();
            for(uint32_t d = 1u; d < T_spaceDim; ++d)
                offset += m_stride[d - 1u] * idx[d];
            return reinterpret_cast<ValueType const*>(reinterpret_cast<char const*>(this->m_ptr) + offset);
        }

        ACCLIB_ALIGN(m_ptr, ValueType*);
        ACCLIB_ALIGN(m_stride, math::Vector<size_t, T_spaceDim - 1>);
    };

    template<typename T_Item>
    struct PitchedAccessor<T_Item, AXES1>
    {
        static constexpr std::uint32_t Dim = AXES1;
        using ValueType = T_Item;
        using ValueRef = ValueType&;

        HOST_DEVICE_INLINE ValueRef operator*()
        {
            return *this->m_ptr;
        }

        HOST_DEVICE_INLINE ValueType const* dataPointer() const
        {
            return this->m_ptr;
        }

        HOST_DEVICE_INLINE ValueType* dataPointer()
        {
            return this->m_ptr;
        }


        PitchedAccessor() = default;

        template<typename T_IndexType>
        HOST_DEVICE_INLINE PitchedAccessor(ValueType* pointer, [[maybe_unused]] math::Vector<T_IndexType, AXES1> const& pitchBytes)
            : m_ptr(pointer)
        {
        }

        HOST_DEVICE_INLINE PitchedAccessor(ValueType* pointer) : m_ptr(pointer)
        {
        }

        PitchedAccessor(PitchedAccessor const&) = default;

        HOST_DEVICE_INLINE ValueType const& operator[](int const idx) const
        {
            return *(m_ptr + idx);
        }

        HOST_DEVICE_INLINE ValueRef operator[](int const idx)
        {
            return *(m_ptr + idx);
        }

        HOST_DEVICE_INLINE ValueType const& operator[](NdVector<AXES1> const& idx) const
        {
            return *(m_ptr + idx.x());
        }

        HOST_DEVICE_INLINE ValueRef operator[](NdVector<AXES1> const& idx)
        {
            return *(m_ptr + idx.x());
        }


    protected:
        ACCLIB_ALIGN(m_ptr, ValueType*);
    };
}
