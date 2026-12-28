
#pragma once

#include "plasmasim/fields/injectedFieldModule/NoOpFunctor.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/Disabled_iface.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPeakEField.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/FunctorResolver.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPhaseSpeed.hpp"

#include <cstdint>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                struct None
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "None";
                    }
                };
            }

            namespace traits
            {
                namespace detail
                {
                    template<>
                    struct GetFunctorInjectedE<profiles::None>
                    {
                        using type = NoOpFunctor;
                    };

                    template<>
                    struct GetFunctorInjectedB<profiles::None>
                    {
                        using type = NoOpFunctor;
                    };

                    template<>
                    struct GetPhaseSpeed<profiles::None>
                    {
                        HOST_INLINE scalar_X operator()() const
                        {
                            return sim.scaledUnits.getLightVelocity();
                        }
                    };

                }

                template<>
                struct GetPeakEField<profiles::None>
                {
                    static constexpr scalar_X value = 0.0_X;
                };
            }
        }
    }
}
