
#pragma once

#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_StartShape, typename T_EndShape>
        class TrajectoryShapePair
        {
            T_StartShape const m_startShape;
            T_EndShape const m_endShape;

        public:
            HOST_DEVICE_INLINE TrajectoryShapePair(
                T_StartShape startShape,
                T_EndShape endShape)
                : m_startShape(startShape)
                , m_endShape(endShape)
            {
            }


            DEVICE_INLINE scalar_X S0(int const shapeNodeIndex) const
            {
                return m_startShape(shapeNodeIndex);
            }

            DEVICE_INLINE scalar_X S1(int const shapeNodeIndex) const
            {
                return m_endShape(shapeNodeIndex);
            }

            DEVICE_INLINE scalar_X DS(int const shapeNodeIndex) const
            {
                return S1(shapeNodeIndex) - S0(shapeNodeIndex);
            }

        };

        template<typename T_StartShape, typename T_EndShape>
        HOST_DEVICE_INLINE auto makeTrajectoryShapePair(
            T_StartShape startShape,
            T_EndShape endShape)
        {
            return TrajectoryShapePair<T_StartShape, T_EndShape>(
                startShape,
                endShape);
        }

    }
}
