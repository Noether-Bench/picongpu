
#pragma once

#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_Ancestor, template<typename> class T_UnaryOp>
    class DataAccessorUnaryMap : public T_Ancestor
    {
    public:
        using Base = T_Ancestor;
        using UnaryOpInstance = T_UnaryOp<typename Base::ValueType>;
        using ValueType = typename UnaryOpInstance::result;

        static constexpr std::uint32_t Dim = Base::Dim;

        HOST_DEVICE_INLINE DataAccessorUnaryMap() = default;

        HOST_DEVICE_INLINE DataAccessorUnaryMap(Base base) : Base(std::move(base))
        {
        }

        HOST_DEVICE_INLINE DataAccessorUnaryMap(DataAccessorUnaryMap const&) = default;

        template<typename T_Coord>
        HOST_DEVICE_INLINE ValueType operator()(T_Coord const& idx) const
        {
            return UnaryOpInstance()(Base::operator[](idx));
        }

        template<typename T_Coord>
        HOST_DEVICE_INLINE ValueType operator[](T_Coord const idx) const
        {
            return UnaryOpInstance()(Base::operator[](idx));
        }
    };
}
