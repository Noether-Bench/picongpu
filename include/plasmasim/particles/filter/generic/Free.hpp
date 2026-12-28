
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/generic/Free_iface.hpp"
#include "plasmasim/particles/functor/User.hpp"

#include <string>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            namespace generic
            {
                namespace acc
                {
                    template<typename T_Callable>
                    struct Free : private T_Callable
                    {
                        using Functor = T_Callable;

                        HOST_DEVICE_INLINE Free(Functor const& filter) : Functor(filter)
                        {
                        }

                        template<typename T_Executor, typename T_ParticleRef>
                        HOST_DEVICE_INLINE bool operator()(T_Executor const&, T_ParticleRef const& particle)
                        {
                            bool const isValid = particle.isHandleLive();

                            return isValid && Functor::operator()(particle);
                        }
                    };
                }

                template<typename T_Callable>
                struct Free : protected functor::User<T_Callable>
                {
                    using Functor = functor::User<T_Callable>;

                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = Free;
                    };

                    HOST_INLINE Free(uint32_t currentStep, IdCounter idCounter) : Functor(currentStep, idCounter)
                    {
                    }

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE acc::Free<Functor> operator()(T_Executor const&, NdVector<spatialDims> const&) const
                    {
                        return acc::Free<Functor>(*static_cast<Functor const*>(this));
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return Functor::name;
                    }

                    static constexpr bool isRepeatable = Functor::isRepeatable;
                };

            }
        }
    }
}
