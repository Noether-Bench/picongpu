
#pragma once

#include "plasmasim/fields/differenceOps/Curl_iface.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace finiteDiff
        {
            template<typename T_Difference>
            struct CrossDifference
            {
                using FiniteStencil = T_Difference;

                using XDifferenceFunctor = decltype(makeDifferenceFunctor<FiniteStencil, 0>());

                using YDifferenceFunctor = decltype(makeDifferenceFunctor<FiniteStencil, 1>());

                using ZDifferenceFunctor = decltype(makeDifferenceFunctor<FiniteStencil, 2>());

                using LowerHalo = typename acclib::math::CT::max<
                    typename acclib::math::CT::max<
                        typename plasmasim::traits::LowerExtentOf<XDifferenceFunctor>::type,
                        typename plasmasim::traits::LowerExtentOf<YDifferenceFunctor>::type>::type,
                    typename plasmasim::traits::LowerExtentOf<ZDifferenceFunctor>::type>::type;

                using UpperHalo = typename acclib::math::CT::max<
                    typename acclib::math::CT::max<
                        typename plasmasim::traits::UpperExtentOf<XDifferenceFunctor>::type,
                        typename plasmasim::traits::UpperExtentOf<YDifferenceFunctor>::type>::type,
                    typename plasmasim::traits::UpperExtentOf<ZDifferenceFunctor>::type>::type;

                HOST_DEVICE_INLINE CrossDifference()
                    : xDifferenceFunctor(makeDifferenceFunctor<FiniteStencil, 0>())
                    , yDifferenceFunctor(makeDifferenceFunctor<FiniteStencil, 1>())
                    , zDifferenceFunctor(makeDifferenceFunctor<FiniteStencil, 2>())
                {
                }

                HOST_DEVICE_INLINE CrossDifference(CrossDifference const&) = default;

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType operator()(T_FieldView const& data) const
                {
                    auto const diffX = xDifference(data);
                    auto const diffY = yDifference(data);
                    auto const diffZ = zDifference(data);
                    return vec3_X{diffY.z() - diffZ.y(), diffZ.x() - diffX.z(), diffX.y() - diffY.x()};
                }

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType xDifference(T_FieldView const& data) const
                {
                    return xDifferenceFunctor(data);
                }

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType yDifference(T_FieldView const& data) const
                {
                    return yDifferenceFunctor(data);
                }

                template<typename T_FieldView>
                HOST_DEVICE_INLINE typename T_FieldView::ValueType zDifference(T_FieldView const& data) const
                {
                    return zDifferenceFunctor(data);
                }

            private:
                XDifferenceFunctor const xDifferenceFunctor;
                YDifferenceFunctor const yDifferenceFunctor;
                ZDifferenceFunctor const zDifferenceFunctor;
            };

        }
    }
}
