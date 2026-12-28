
#pragma once

#include "plasmasim/defines.hpp"

#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace functor
        {
            template<typename T_Callable>
            struct User : public T_Callable
            {
                using Functor = T_Callable;

                template<typename LazyFunctor = Functor>
                HOST_INLINE User(
                    uint32_t currentStep,
                    IdCounter,
                    std::enable_if_t<
                        !std::is_default_constructible_v<LazyFunctor>
                        && std::is_constructible_v<LazyFunctor, uint32_t>>* = 0)
                    : Functor(currentStep)
                {
                }

                template<typename LazyFunctor = Functor>
                HOST_INLINE User(
                    uint32_t currentStep,
                    IdCounter idCounter,
                    std::enable_if_t<
                        !std::is_default_constructible_v<LazyFunctor>
                        && std::is_constructible_v<LazyFunctor, uint32_t, IdCounter>>* = 0)
                    : Functor(currentStep, idCounter)
                {
                }

                template<typename LazyFunctor = Functor>
                HOST_INLINE User(
                    uint32_t,
                    IdCounter,
                    std::enable_if_t<std::is_default_constructible_v<LazyFunctor>>* = nullptr)
                    : Functor()
                {
                }
            };
        }
    }
}
