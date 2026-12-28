
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/dimensions/NdVector.hpp"

namespace acclib
{
    template<typename T_Ancestor>
    struct DataAccessor : T_Ancestor
    {
        using Base = T_Ancestor;
        using typename Base::ValueRef;
        using typename Base::ValueType;

        DataAccessor() = default;

        HOST_DEVICE_INLINE DataAccessor(Base base) : Base{std::move(base)}
        {
        }

        DataAccessor(DataAccessor const&) = default;

        HOST_DEVICE_INLINE decltype(auto) operator()(NdVector<Base::Dim> const& idx = {}) const
        {
            return Base::operator[](idx);
        }

        HOST_DEVICE_INLINE decltype(auto) operator()(NdVector<Base::Dim> const& idx = {})
        {
            return Base::operator[](idx);
        }

        HOST_DEVICE_INLINE DataAccessor shift(NdVector<Base::Dim> const& offset) const
        {
            DataAccessor result(*this);
            result.m_ptr = const_cast<typename Base::ValueType*>(&((*this)(offset)));
            return result;
        }
    };
}
