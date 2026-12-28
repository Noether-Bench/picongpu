
#pragma once

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_FieldView, typename T_AxisOrdering>
        class AxisReorderedFieldAccess
        {
            T_FieldView m_fieldView;

        public:
            HOST_DEVICE_INLINE AxisReorderedFieldAccess(T_FieldView& fieldView) : m_fieldView(fieldView)
            {
            }

            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE decltype(auto) get(acclib::NdVector<AXES2> const& idx)
            {
                using namespace acclib;

                constexpr uint32_t dim = T_FieldView::Dim;
                static_assert(dim == AXES2);

                constexpr auto x = T_AxisOrdering::x::value;
                constexpr auto y = T_AxisOrdering::y::value;

                using ComponentPositionIdx = typename T_AxisOrdering::template at<T_componentIdx>::type;
                constexpr auto componentPositionIdx = ComponentPositionIdx::value;

                NdVector<AXES2> reorderedIdx;
                reorderedIdx[x] = idx.x();
                reorderedIdx[y] = idx.y();

                return m_fieldView(reorderedIdx)[componentPositionIdx];
            }

            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE decltype(auto) get(acclib::NdVector<AXES3> const& idx)
            {
                constexpr uint32_t dim = T_FieldView::Dim;
                static_assert(dim == AXES3);

                constexpr auto x = T_AxisOrdering::x::value;
                constexpr auto y = T_AxisOrdering::y::value;
                constexpr auto z = T_AxisOrdering::z::value;

                using ComponentPositionIdx = typename T_AxisOrdering::template at<T_componentIdx>::type;
                constexpr auto componentPositionIdx = ComponentPositionIdx::value;

                acclib::NdVector<AXES3> reorderedIdx;
                reorderedIdx[x] = idx.x();
                reorderedIdx[y] = idx.y();
                reorderedIdx[z] = idx.z();
                return m_fieldView(reorderedIdx)[componentPositionIdx];
            }

            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE decltype(auto) get(int x, int y)
            {
                return get<T_componentIdx>(acclib::NdVector<AXES2>(x, y));
            }

            template<uint32_t T_componentIdx>
            HOST_DEVICE_INLINE decltype(auto) get(int x, int y, int z)
            {
                return get<T_componentIdx>(acclib::NdVector<AXES3>(x, y, z));
            }

        };

        template<typename T_AxisOrdering, typename T_FieldView>
        HOST_DEVICE_INLINE auto makeAxisReorderedFieldAccess(T_FieldView& fieldView)
        {
            return AxisReorderedFieldAccess<T_FieldView, T_AxisOrdering>{fieldView};
        }
    }
}
