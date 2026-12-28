
#pragma once

#include "acclib/workerTeam/Worker.hpp"
#include "acclib/static_assert.hpp"
#include "acclib/types.hpp"

#include <acclib/identifier/value_slot.hpp>

#include <boost/core/ignore_unused.hpp>

#include <string>
#include <type_traits>

namespace acclib
{
    namespace functor
    {
        namespace acc
        {
            template<typename T_UserCallable, uint32_t T_argCount, typename T_CallResult>
            struct Interface : public T_UserCallable
            {
                using CustomFunctor = T_UserCallable;

                HOST_DEVICE_INLINE Interface(CustomFunctor const& functor) : CustomFunctor(functor)
                {
                }

                template<typename T_Executor, typename... T_Args>
                HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, T_Args&&... args) -> T_CallResult
                {
                    ACCLIB_CASSERT_MSG_TYPE(
                        __user_functor_has_wrong_number_of_arguments,
                        CustomFunctor,
                        T_argCount == sizeof...(args));

                    using CallbackResultType
                        = decltype(alpaka::core::declval<CustomFunctor>()(worker, std::forward<T_Args>(args)...));

                    ACCLIB_CASSERT_MSG(
                        __wrong_user_functor_return_type,
                        std::is_same_v<CallbackResultType, T_CallResult>);
                    return (*static_cast<CustomFunctor*>(this))(worker, args...);
                }
            };

        }

        template<typename T_UserCallable, uint32_t T_argCount, typename T_CallResult>
        struct Interface : private T_UserCallable
        {
            using CustomFunctor = T_UserCallable;

            template<typename LazyFunctor = CustomFunctor>
            HOST_INLINE Interface(
                uint32_t const currentStep,
                [[maybe_unused]] IdCounter idCounter,
                std::enable_if_t<
                    !std::is_default_constructible_v<LazyFunctor>
                    && std::is_constructible_v<LazyFunctor, uint32_t>>* = nullptr)
                : CustomFunctor(currentStep)
            {
            }

            template<typename LazyFunctor = CustomFunctor>
            HOST_INLINE Interface(
                uint32_t const currentStep,
                IdCounter idCounter,
                std::enable_if_t<
                    !std::is_default_constructible_v<LazyFunctor>
                    && std::is_constructible_v<LazyFunctor, uint32_t, IdCounter>>* = nullptr)
                : CustomFunctor(currentStep, idCounter)
            {
            }

            template<typename LazyFunctor = CustomFunctor>
            HOST_INLINE Interface(
                [[maybe_unused]] uint32_t const currentStep,
                [[maybe_unused]] IdCounter idCounter,
                std::enable_if_t<std::is_default_constructible_v<LazyFunctor>>* = nullptr)
                : CustomFunctor()
            {
            }

            template<typename T_ShiftType, typename T_Executor, typename... T_Args>
            HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, T_ShiftType const& domainOriginCells, T_Args&&... args) const
                -> acc::Interface<
                    decltype(alpaka::core::declval<
                             CustomFunctor>()(worker, domainOriginCells, std::forward<T_Args>(args)...)),
                    T_argCount,
                    T_CallResult>
            {
                return (*static_cast<CustomFunctor const*>(this))(worker, domainOriginCells, std::forward<T_Args>(args)...);
            }

            HOST_INLINE static std::string getName()
            {
                return CustomFunctor::getName();
            }
        };

    }
}
