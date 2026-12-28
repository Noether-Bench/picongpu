

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            class UserFunctorInjectedE
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_DEVICE_INLINE UserFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const fieldValueSI = vec3_X(0.0_X, 0.0_X, 0.0_X);
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            class UserFunctorInjectedB
            {
            public:
                ACCLIB_ALIGN(m_fieldUnit, vec3_64 const);

                HOST_DEVICE_INLINE UserFunctorInjectedB(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : m_fieldUnit(siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const fieldValueSI = vec3_X(0.0_X, 0.0_X, 0.0_X);
                    return fieldValueSI / precisionConvert<scalar_X>(m_fieldUnit);
                }
            };

            using UserProfile = profiles::Free<UserFunctorInjectedE, UserFunctorInjectedB>;

            using XLow = profiles::None;
            using XHigh = profiles::None;
            using YLow = profiles::None;
            using YHigh = profiles::None;
            using ZLow = profiles::None;
            using ZHigh = profiles::None;

            constexpr int32_t SURFACE_OFFSETS[3][2] = {
                {16, -16},
                {16, -16},
                {16, -16}
            };

        }
    }
}
