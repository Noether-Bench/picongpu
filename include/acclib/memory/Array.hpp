
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace memory
    {
        template<typename T_Item, size_t T_size>
        struct Array
        {
            using value_type = T_Item;
            using size_type = size_t;
            using reference = value_type&;
            using const_reference = value_type const&;
            using pointer = value_type*;
            using const_pointer = value_type const*;

            HOST_DEVICE_INLINE
            constexpr size_type size() const
            {
                return T_size;
            }

            HOST_DEVICE_INLINE
            constexpr size_type max_size() const
            {
                return T_size;
            }

            HOST_DEVICE_INLINE
            pointer data()
            {
                return reinterpret_cast<pointer>(m_data);
            }

            HOST_DEVICE_INLINE
            const_pointer data() const
            {
                return reinterpret_cast<const_pointer>(m_data);
            }


            Array() = default;

            template<typename... T_Args>
            HOST_DEVICE_INLINE Array(T_Args&&... args)
            {
                for(size_type i = 0; i < size(); ++i)
                    reinterpret_cast<T_Item*>(m_data)[i] = std::move(T_Item{std::forward<T_Args>(args)...});
            }

            template<typename T_Idx>
            HOST_DEVICE_INLINE const_reference operator[](T_Idx const idx) const
            {
                return reinterpret_cast<T_Item const*>(m_data)[idx];
            }

            template<typename T_Idx>
            HOST_DEVICE_INLINE reference operator[](T_Idx const idx)
            {
                return reinterpret_cast<T_Item*>(m_data)[idx];
            }


        private:
            uint8_t m_data alignas(alignof(T_Item))[T_size * sizeof(T_Item)];
        };

    }
}
