

#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib
{
    template<typename T_Ancestor>
    struct DataAccessorDim1 : protected T_Ancestor
    {
        using Base = T_Ancestor;
        static constexpr std::uint32_t Dim = Base::Dim;
        using ValueType = typename Base::ValueType;

        HOST_DEVICE_INLINE DataAccessorDim1(NdVector<Dim> const& fullExtent) : Base(), fullExtent(fullExtent)
        {
        }

        HOST_DEVICE_INLINE DataAccessorDim1(Base base, NdVector<Dim> const& fullExtent)
            : Base(std::move(base))
            , fullExtent(fullExtent)
        {
        }

        DataAccessorDim1(DataAccessorDim1 const&) = default;

        HOST_DEVICE_INLINE decltype(auto) operator()(NdVector<AXES1> const& idx = {}) const
        {
            return (*this)[idx.x()];
        }

        HOST_DEVICE_INLINE decltype(auto) operator()(NdVector<AXES1> const& idx = {})
        {
            return (*this)[idx.x()];
        }

        HOST_DEVICE_INLINE decltype(auto) operator[](int const idx) const
        {
            return Base::operator[](acclib::math::linearToNdCoords(fullExtent, idx));
        }

        HOST_DEVICE_INLINE decltype(auto) operator[](int const idx)
        {
            return Base::operator[](acclib::math::linearToNdCoords(fullExtent, idx));
        }

    private:
        ACCLIB_ALIGN(fullExtent, NdVector<Dim> const);
    };
}
