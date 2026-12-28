
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/Free_iface.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPeakEField.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/FunctorResolver.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPhaseSpeed.hpp"

#include <cstdint>
#include <string>
#include <type_traits>

#include <nlohmann/json.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                template<typename T_FunctorInjectedElectric, typename T_FunctorInjectedB>
                struct Free
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "Free";
                    }
                };
            }

            namespace traits
            {
                namespace detail
                {
                    template<typename T_FunctorInjectedElectric, typename T_FunctorInjectedB>
                    struct GetFunctorInjectedE<profiles::Free<T_FunctorInjectedElectric, T_FunctorInjectedB>>
                    {
                        using type = T_FunctorInjectedElectric;
                    };

                    template<typename T_FunctorInjectedElectric, typename T_FunctorInjectedB>
                    struct GetFunctorInjectedB<profiles::Free<T_FunctorInjectedElectric, T_FunctorInjectedB>>
                    {
                        using type = T_FunctorInjectedB;
                    };

                    template<typename T_FunctorInjectedElectric, typename T_FunctorInjectedB>
                    struct GetPhaseSpeed<profiles::Free<T_FunctorInjectedElectric, T_FunctorInjectedB>>
                    {
                        HOST_INLINE scalar_X operator()() const
                        {
                            return sim.scaledUnits.getLightVelocity();
                        }
                    };

                }

                template<typename T_FunctorInjectedElectric, typename T_FunctorInjectedB>
                struct GetPeakEField<profiles::Free<T_FunctorInjectedElectric, T_FunctorInjectedB>>
                {
                    static constexpr scalar_X value = 0.0_X;
                };
            }
        }
    }
}
