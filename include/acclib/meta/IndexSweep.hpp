
#pragma once

#include "acclib/meta/TypeAccessors.hpp"

#include <boost/mpl/apply.hpp>

#include <type_traits>

namespace acclib::meta
{
    template<typename List, typename T_Callable, typename T_Projector = meta::accessors::Identity<>>
    struct IndexSweep
    {
        template<typename X>
        using BindFunctor =
            typename boost::mpl::apply1<T_Callable, typename boost::mpl::apply1<T_Projector, X>::type>::type;

        using BoundFunctors = mp_transform<BindFunctor, List>;

        template<typename... T_CallArgs>
        HOST_DEVICE_INLINE void operator()(T_CallArgs&&... ts) const
        {
            invokeEachFunctor(BoundFunctors{}, std::forward<T_CallArgs>(ts)...);
        }

    private:
        ACCLIB_NO_NVCC_HDWARNING
        template<typename... TFunctors, typename... TArgs>
        HOST_DEVICE_INLINE void invokeEachFunctor(mp_list<TFunctors...>, TArgs&&... args) const
        {
            (TFunctors{}(std::forward<TArgs>(args)...), ...);
        }
    };
}
