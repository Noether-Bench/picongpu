
#pragma once

#include "acclib/filter/Interface.hpp"
#include "acclib/workerTeam/Worker.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/apply.hpp>

#include <string>

namespace acclib
{
    namespace functor
    {
        namespace acc
        {
            template<typename T_BoolCombiner, typename T_Predicate, typename T_Callable>
            struct Filtered
                : private T_Predicate
                , public T_Callable
            {
                using Filter = T_Predicate;
                using Functor = T_Callable;

                HOST_DEVICE_INLINE Filtered(Filter const& filter, Functor const& functor) : Filter(filter), Functor(functor)
                {
                }

                template<typename T_Executor, typename... T_Args>
                HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, T_Args&&... args) -> void
                {
                    bool const mergedFlag
                        = T_BoolCombiner{}((*static_cast<Filter*>(this))(worker, std::forward<T_Args>(args))...);

                    if(mergedFlag)
                        (*static_cast<Functor*>(this))(worker, args...);
                }
            };

        }

        template<typename T_BoolCombiner, typename T_Predicate, typename T_Callable>
        struct Filtered;

        template<
            typename T_BoolCombiner,
            typename T_Predicate,
            typename T_Callable,
            uint32_t T_functorArgCount

            >
        struct Filtered<
            T_BoolCombiner,
            filter::Interface<T_Predicate, 1u>,
            Interface<T_Callable, T_functorArgCount, void>>
            : private filter::Interface<T_Predicate, 1u>
            , Interface<T_Callable, T_functorArgCount, void>
        {
            template<typename... T_Settings>
            struct apply
            {
                using type = Filtered<
                    T_BoolCombiner,
                    typename boost::mpl::apply<T_Predicate, T_Settings...>::type,
                    typename boost::mpl::apply<T_Callable, T_Settings...>::type>;
            };

            using Filter = filter::Interface<T_Predicate, 1u>;
            using Functor = Interface<T_Callable, T_functorArgCount, void>;

            template<typename LazyFunctor = Functor>
            HOST_INLINE Filtered(uint32_t const currentStep, IdCounter idCounter)
                : Filter(currentStep, idCounter)
                , Functor(currentStep, idCounter)
            {
            }

            template<typename T_ShiftType, typename T_Executor>
            HOST_DEVICE_INLINE auto operator()(T_Executor const& worker, T_ShiftType const& domainOriginCells) const -> acc::Filtered<
                T_BoolCombiner,
                decltype(alpaka::core::declval<Filter>()(worker, domainOriginCells)),
                decltype(alpaka::core::declval<Functor>()(worker, domainOriginCells))>
            {
                return acc::Filtered<
                    T_BoolCombiner,
                    decltype(alpaka::core::declval<Filter>()(worker, domainOriginCells)),
                    decltype(alpaka::core::declval<Functor>()(worker, domainOriginCells))>(
                    (*static_cast<Filter const*>(this))(worker, domainOriginCells),
                    (*static_cast<Functor const*>(this))(worker, domainOriginCells));
            }

            HOST_INLINE std::string getName() const
            {
                return Filter::getName() + std::string("_") + Functor::getName();
            }
        };

    }
}
