
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/particles/manipulators/generic/Free_iface.hpp"

#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace generic
            {
                namespace acc
                {
                    template<typename T_Callable>
                    struct Free : private T_Callable
                    {
                        using Functor = T_Callable;

                        HOST_DEVICE_INLINE Free(Functor const& manipulators) : Functor(manipulators)
                        {
                        }

                        template<typename T_Executor, typename... T_Args>
                        HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, T_Args&&... args)
                            -> decltype(std::declval<Functor>()(worker, std::forward<T_Args>(args)...))
                        {
                            Functor::operator()(worker, std::forward<T_Args>(args)...);
                        }

                        template<typename T_Executor, typename... T_Args>
                        HOST_DEVICE_INLINE auto operator()(T_Executor const&, T_Args&&... args)
                            -> decltype(std::declval<Functor>()(std::forward<T_Args>(args)...))
                        {
                            Functor::operator()(std::forward<T_Args>(args)...);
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
                };

            }
        }
    }
}
