
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace math
    {
        namespace besselFuncs
        {
            template<typename T_Item>
            struct I1;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename I1<T_Item>::result i1(T_Item const& x)
            {
                return I1<T_Item>()(x);
            }

            template<typename T_Item>
            struct I0;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename I0<T_Item>::result i0(T_Item const& x)
            {
                return I0<T_Item>()(x);
            }

            template<typename T_Item>
            struct J0;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename J0<T_Item>::result j0(T_Item const& x)
            {
                return J0<T_Item>()(x);
            }

            template<typename T_Item>
            struct J1;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename J1<T_Item>::result j1(T_Item const& x)
            {
                return J1<T_Item>()(x);
            }

            template<typename T_Item>
            struct J0e;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename J0e<T_Item>::result j0e(T_Item const& z)
            {
                return J0e<T_Item>()(z);
            }

            template<typename T_Item>
            struct J1e;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename J1e<T_Item>::result j1e(T_Item const& z)
            {
                return J1e<T_Item>()(z);
            }

            template<typename T_OrderType, typename T_ScalarType>
            struct Jn;

            template<typename T_OrderType, typename T_ScalarType>
            HOST_DEVICE_INLINE typename Jn<T_OrderType, T_ScalarType>::result jn(T_OrderType const& n, T_ScalarType const& x)
            {
                return Jn<T_OrderType, T_ScalarType>()(n, x);
            }

            template<typename T_Item>
            struct Y0;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename Y0<T_Item>::result y0(T_Item const& x)
            {
                return Y0<T_Item>()(x);
            }

            template<typename T_Item>
            struct Y1;

            template<typename T_Item>
            HOST_DEVICE_INLINE typename Y1<T_Item>::result y1(T_Item const& x)
            {
                return Y1<T_Item>()(x);
            }

            template<typename T_OrderType, typename T_ScalarType>
            struct Yn;

            template<typename T_OrderType, typename T_ScalarType>
            HOST_DEVICE_INLINE typename Yn<T_OrderType, T_ScalarType>::result yn(T_OrderType const& n, T_ScalarType const& x)
            {
                return Yn<T_OrderType, T_ScalarType>()(n, x);
            }

        }
    }
}

#include "acclib/algorithms/math/precision/BesselSpecializations.hpp"
