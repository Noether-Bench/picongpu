
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/generic/RandomizedFunctor_iface.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/position/CellOffsetWithRng_iface.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/random/distributions/Normal.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace singlePtcl
            {
                namespace acc
                {

                    template<typename T_ParamHolder, typename T_ValueOp>
                    struct ThermalSpread;

                    template<typename T_Callable, typename T_ValueOp>
                    struct FreeThermalSpread;

                }

                namespace param
                {
                    struct ThermalSpreadCfg
                    {
                        static constexpr scalar_64 temperature = 0.0;
                    };

                    struct ThermalSpreadFunctor
                    {

                        HOST_INLINE ThermalSpreadFunctor()
                        {
                        }

                        HOST_INLINE ThermalSpreadFunctor(uint32_t currentStep)
                        {
                        }


                        HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
                        {
                            return 0.0_X;
                        }
                    };
                }


                template<
                    typename T_ParamHolder = param::ThermalSpreadCfg,
                    typename T_ValueOp = acclib::math::operation::Add>
                using ThermalSpread = generic::RandomizedFunctor<
                    acc::ThermalSpread<T_ParamHolder, T_ValueOp>,
                    acclib::random::distributions::Normal<scalar_X>>;

                template<
                    typename T_ThermalSpec = param::ThermalSpreadFunctor,
                    typename T_ValueOp = acclib::math::operation::Add>
                using FreeThermalSpread = CellOffsetWithRng<
                    acc::FreeThermalSpread<T_ThermalSpec, T_ValueOp>,
                    acclib::random::distributions::Normal<scalar_X>>;


            }
        }
    }
}
