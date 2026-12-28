
#pragma once

#include "acclib/dimensions/NdVector.hpp"

namespace acclib
{
    template<unsigned T_spaceDim>
    class ExtentLayout
    {
    public:
        HOST_DEVICE_INLINE ExtentLayout() : m_coreExtentND(NdVector<T_spaceDim>::create(1)), m_guardExtentND(NdVector<T_spaceDim>::create(0))
        {
        }

        HOST_DEVICE_INLINE ExtentLayout(NdVector<T_spaceDim> const& totalExtentND, NdVector<T_spaceDim> const& guardExtentND = NdVector<T_spaceDim>())
            : m_coreExtentND(totalExtentND)
            , m_guardExtentND(guardExtentND)
        {
        }

        HOST_DEVICE_INLINE NdVector<T_spaceDim> totalExtentND() const
        {
            return m_coreExtentND + m_guardExtentND + m_guardExtentND;
        }

        HOST_DEVICE_INLINE NdVector<T_spaceDim> coreExtentND() const
        {
            return m_coreExtentND;
        }

        HOST_DEVICE_INLINE NdVector<T_spaceDim> guardExtentND() const
        {
            return m_guardExtentND;
        }

    private:
        NdVector<T_spaceDim> m_coreExtentND;
        NdVector<T_spaceDim> m_guardExtentND;
    };

}
