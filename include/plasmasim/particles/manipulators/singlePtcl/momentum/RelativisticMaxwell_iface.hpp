
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/manipulators/generic/RandomizedFunctor_iface.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/position/CellOffsetWithRng_iface.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/random/distributions/Uniform.hpp>

#include <cstdint>

namespace plasmasim::particles::manipulators::singlePtcl
{
    namespace acc
    {

        template<typename T_ParamHolder, typename T_ValueOp>
        struct RelativisticMaxwell;

        template<typename T_Callable, typename T_ValueOp>
        struct FreeRelativisticMaxwell;

    }

    namespace param
    {
        struct RelativisticMaxwellCfg
        {
            static constexpr scalar_64 temperature = 0.0;
        };

        struct RelativisticMaxwellSpec
        {

            HOST_INLINE RelativisticMaxwellSpec()
            {
            }

            HOST_INLINE RelativisticMaxwellSpec(uint32_t currentStep)
            {
            }


            HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
            {
                return 0.0_X;
            }
        };
    }


    template<typename T_ParamHolder = param::RelativisticMaxwellCfg, typename T_ValueOp = acclib::math::operation::Add>
    using RelativisticMaxwell = generic::RandomizedFunctor<
        acc::RelativisticMaxwell<T_ParamHolder, T_ValueOp>,
        acclib::random::distributions::Uniform<acclib::random::distributions::uniform::ExcludeLowerBound<scalar_X>>>;

    template<
        typename T_RelativisticSpec = param::RelativisticMaxwellSpec,
        typename T_ValueOp = acclib::math::operation::Add>
    using FreeRelativisticMaxwell = CellOffsetWithRng<
        acc::FreeRelativisticMaxwell<T_RelativisticSpec, T_ValueOp>,
        acclib::random::distributions::Uniform<acclib::random::distributions::uniform::ExcludeLowerBound<scalar_X>>>;


}
