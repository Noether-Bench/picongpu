
#pragma once

#include "acclib/math/Vector.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/memory/shared/Allocate.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_Item, typename T_Extent, uint32_t T_slotId = 0, uint32_t T_spaceDim = T_Extent::dim>
    struct SharedAccessor
    {
        static constexpr std::uint32_t Dim = T_spaceDim;

        using ValueType = T_Item;
        using ValueRef = ValueType&;
        using Extent = T_Extent;

        HOST_DEVICE_INLINE
        SharedAccessor(ValueType* pointer = nullptr) : m_ptr(pointer)
        {
        }

        HOST_DEVICE_INLINE SharedAccessor(SharedAccessor const&) = default;

        HOST_DEVICE_INLINE ValueRef operator*()
        {
            return *m_ptr;
        }

        HOST_DEVICE_INLINE ValueType const* dataPointer() const
        {
            return m_ptr;
        }

        HOST_DEVICE_INLINE ValueType* dataPointer()
        {
            return m_ptr;
        }

        template<typename T_IndexType>
        HOST_DEVICE_INLINE T_Item const& operator[](math::Vector<T_IndexType, T_spaceDim> const& idx) const
        {
            return *ptr(idx);
        }

        template<typename T_IndexType>
        HOST_DEVICE_INLINE T_Item& operator[](math::Vector<T_IndexType, T_spaceDim> const& idx)
        {
            return *const_cast<T_Item*>(ptr(idx));
        }


        template<typename T_Executor>
        DEVICE_INLINE static SharedAccessor init(T_Executor const& worker)
        {
            auto& mem_shm
                = memory::shared::allocate<T_slotId, memory::Array<ValueType, math::CT::extentProd<Extent>::type::value>>(
                    worker);
            return {mem_shm.data()};
        }

    private:
        template<typename T_TileExtent, uint32_t T_shapeDim>
        struct ExtentStride;

        template<typename T_TileExtent>
        struct ExtentStride<T_TileExtent, AXES3>
        {
            using type = math::CT::Int<T_TileExtent::x::value, T_TileExtent::x::value * T_TileExtent::y::value>;
        };

        template<typename T_TileExtent>
        struct ExtentStride<T_TileExtent, AXES2>
        {
            using type = math::CT::Int<T_TileExtent::x::value>;
        };

        HOST_DEVICE_INLINE T_Item const* ptr(NdVector<T_spaceDim> const& idx) const
        {
            int offset = idx.x();

            if constexpr(Dim >= AXES2)
            {
                using Pitch = typename ExtentStride<Extent, Extent::dim>::type;
                for(uint32_t d = 1u; d < T_spaceDim; ++d)
                    offset += idx[d] * Pitch::toRuntimeVector()[d - 1];
            }
            return m_ptr + offset;
        }

    protected:
        ACCLIB_ALIGN(m_ptr, ValueType*);
    };
}
