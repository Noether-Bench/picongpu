
#pragma once

#include "acclib/particles/boostAdapters/SequenceMixin.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace math
    {
        namespace boostMetaLib = boost::mpl;

        template<typename T_KeyTypePair>
        struct KeyedValue
        {
            using Key = mp_first<T_KeyTypePair>;
            using ValueType = mp_second<T_KeyTypePair>;

            ValueType value;
        };

        template<typename T_KeyToType>
        struct KeyedTuple : protected SequenceMixin<T_KeyToType, KeyedValue>
        {
            template<typename T_Key>
            using KeyedValueFor = KeyedValue<mp_map_find<T_KeyToType, T_Key>>;

            template<typename T_Key>
            HOST_DEVICE_INLINE auto& operator[](T_Key const& key)
            {
                return static_cast<KeyedValueFor<T_Key>&>(*this).value;
            }

            template<typename T_Key>
            HOST_DEVICE_INLINE const auto& operator[](T_Key const& key) const
            {
                return static_cast<KeyedValueFor<T_Key>&>(*this).value;
            }

        };

    }
}
