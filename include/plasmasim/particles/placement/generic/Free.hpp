
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/generic/Free_iface.hpp"

#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace generic
            {
                namespace acc
                {
                    template<typename T_Callable>
                    struct Free : private T_Callable
                    {
                        using Functor = T_Callable;

                        HOST_DEVICE_INLINE Free(Functor const& functor) : Functor(functor)
                        {
                        }

                        template<typename T_Executor, typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_Executor const&, T_ParticleRef& particle)
                        {
                            Functor::operator()(particle);
                        }

                        template<typename T_ParticleRef>
                        HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
                        {
                            return Functor::template macroCountForCell<T_ParticleRef>(expectedPartsPerCell);
                        }
                    };
                }

                template<typename T_Callable>
                struct Free : protected T_Callable
                {
                    using Functor = T_Callable;

                    template<typename T_SpeciesArg>
                    struct apply
                    {
                        using type = Free;
                    };

                    template<typename LazyFunctor = Functor>
                    HOST_INLINE Free(
                        uint32_t currentStep,
                        std::enable_if_t<
                            !std::is_default_constructible_v<LazyFunctor>
                            && std::is_constructible_v<LazyFunctor, uint32_t>>* = 0)
                        : Functor(currentStep)
                    {
                    }

                    template<typename LazyFunctor = Functor>
                    HOST_INLINE Free(uint32_t, std::enable_if_t<std::is_default_constructible_v<LazyFunctor>>* = nullptr)
                        : Functor()
                    {
                    }

                    template<typename T, typename T_Executor>
                    HOST_DEVICE_INLINE acc::Free<Functor> operator()(T_Executor const& worker, T const&) const
                    {
                        return acc::Free<Functor>(*static_cast<Functor const*>(this));
                    }
                };

            }
        }
    }
}
