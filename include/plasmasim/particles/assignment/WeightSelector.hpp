
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace shapes
    {
        template<typename T_ShapeWeightFunctor>
        struct Jit
        {
            scalar_X const cellPosition;

            HOST_DEVICE_INLINE Jit(scalar_X const position, [[maybe_unused]] bool const isInBaseCell)
                : cellPosition(position)
            {
            }

            HOST_DEVICE_INLINE Jit(scalar_X const position) : cellPosition(position)
            {
            }

            HOST_DEVICE_INLINE scalar_X operator()(int const supportIndex) const
            {
                return T_ShapeWeightFunctor()(scalar_X(supportIndex) - cellPosition);
            }
        };

        template<typename T_ShapeWeightFunctor>
        struct Cached
        {
            HOST_DEVICE_INLINE Cached(scalar_X const position, bool const isInBaseCell)
                : gridWeights(evaluateAll(position, isInBaseCell))
            {
            }

            HOST_DEVICE_INLINE static auto evaluateAll(scalar_X const position, bool const isInBaseCell)
            {
                bool const shiftedCell = !isInBaseCell;
                return T_ShapeWeightFunctor().gridWeights(position, shiftedCell);
            }

            HOST_DEVICE_INLINE scalar_X operator()(int const supportIndex) const
            {
                return gridWeights[slot(supportIndex)];
            }

            HOST_DEVICE_INLINE static constexpr int slot(int const supportIndex)
            {
                return supportIndex - T_ShapeWeightFunctor::begin;
            }

            using GridWeightsType = decltype(T_ShapeWeightFunctor().gridWeights(
                alpaka::core::declval<scalar_X>(),
                alpaka::core::declval<bool>()));
            GridWeightsType gridWeights;
        };

    }
}
