
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/differenceOps/BackwardDifference.hpp"
#include "plasmasim/fields/differenceOps/DifferenceOp_iface.hpp"
#include "plasmasim/fields/differenceOps/ForwardDifference.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor_iface.hpp"
#include "plasmasim/fields/differenceOps/ZeroDifference.hpp"

#include <cstdint>

namespace plasmasim::fields::finiteDiff
{
    struct DifferenceFunctorConcept
    {
        template<typename T_FieldView>
        HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const;
    };

    template<typename T_Difference, uint32_t T_axisIdx>
    using DifferenceFunctor = typename traits::DifferenceFunctor<T_Difference, T_axisIdx>::type;

    namespace detail
    {
        template<typename T_Difference, uint32_t T_axisIdx, bool T_isSpatialAxis>
        struct MakeDifferenceFunctor
        {
            using type = DifferenceFunctor<T_Difference, T_axisIdx>;
        };

        template<typename T_Difference, uint32_t T_axisIdx>
        struct MakeDifferenceFunctor<T_Difference, T_axisIdx, false>
        {
            using type = DifferenceFunctor<Zero, T_axisIdx>;
        };

        template<typename T_Difference, uint32_t T_axisIdx>
        using MakeDifferenceFunctor_t = typename MakeDifferenceFunctor<
              T_Difference,
              T_axisIdx,
              T_axisIdx < spatialDims
        >::type;
    }

    template<typename T_Difference, uint32_t T_axisIdx>
    HOST_DEVICE_INLINE auto makeDifferenceFunctor()
    {
        return detail::MakeDifferenceFunctor_t<T_Difference, T_axisIdx>{};
    }
}
