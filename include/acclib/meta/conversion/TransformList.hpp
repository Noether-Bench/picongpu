
#pragma once

#include "acclib/meta/MetaListLib.hpp"
#include "acclib/meta/TypeAccessors.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/apply.hpp>

namespace acclib
{
    template<typename T_TypeSequence, typename T_ElementOp, typename T_Projector = meta::accessors::Identity<>>
    struct TransformList
    {
        template<typename X>
        using Op =
            typename boost::mpl::apply1<T_ElementOp, typename boost::mpl::apply1<T_Projector, X>::type>::type;

        using type = mp_transform<Op, T_TypeSequence>;
    };

}
