
#pragma once

#include "acclib/algorithms/math.hpp"
#include "acclib/random/distributions/Uniform.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            template<typename T_Item, typename T_PrngMethod>
            class GaussianPairSampler : Uniform<uniform::ExcludeLowerBound<T_Item>, T_PrngMethod>
            {
                struct PendingDeviate
                {
                    T_Item value;
                    bool ready = false;
                };

                PendingDeviate pending;

                using PrngMethod = T_PrngMethod;
                using FlatDraw = Uniform<uniform::ExcludeLowerBound<T_Item>, PrngMethod>;
                using TaskPhaseType = typename PrngMethod::TaskPhaseType;

                template<typename T_Executor>
                DEVICE_INLINE T_Item drawGaussian(T_Executor const& worker, TaskPhaseType& state)
                {
                    constexpr T_Item fullTurnAngle = 6.2831853071795860;

                    T_Item u1 = FlatDraw::operator()(worker, state);
                    T_Item u2 = FlatDraw::operator()(worker, state) * fullTurnAngle;

                    return splitPolarPair(radiusOf(u1), u2);
                }

                DEVICE_INLINE static T_Item radiusOf(T_Item uniformDraw)
                {
                    return acclib::math::sqrt(T_Item(-2.0) * acclib::math::log(uniformDraw));
                }

                DEVICE_INLINE T_Item splitPolarPair(T_Item magnitude, T_Item angle)
                {
                    T_Item firstDeviate;
                    acclib::math::sincos(angle, firstDeviate, pending.value);

                    firstDeviate *= magnitude;
                    pending.value *= magnitude;
                    pending.ready = true;
                    return firstDeviate;
                }

            public:
                using result_type = T_Item;

                template<typename T_Executor>
                DEVICE_INLINE result_type operator()(T_Executor const& worker, TaskPhaseType& state)
                {
                    if(!pending.ready)
                        return drawGaussian(worker, state);

                    pending.ready = false;
                    return pending.value;
                }
            };

        }
    }
}
