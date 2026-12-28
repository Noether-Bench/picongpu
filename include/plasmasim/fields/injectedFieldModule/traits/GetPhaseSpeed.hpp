
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelationSolver.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/FunctorResolver.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/meta/conversion/Unique.hpp>

#include <cstdint>
#include <type_traits>

namespace plasmasim::fields::injectedFieldModule::traits
{
    namespace detail
    {
        template<typename T_Scaled>
        HOST_INLINE scalar_X wavePhaseSpeed()
        {
            auto const angFreq = acclib::math::Pi<scalar_64>::doubleValue
                               * static_cast<scalar_64>(sim.scaledUnits.getLightVelocity() / T_Scaled::LASER_WAVELENGTH);
            auto const direction = vec3_64{T_Scaled::HEADING_CODE_X, T_Scaled::HEADING_CODE_Y, T_Scaled::HEADING_CODE_Z};
            auto const kMag = emSchemes::FreqWavenumberRelationSolver<FieldUpdater>{}(angFreq, direction);
            auto const phaseSpeed = angFreq / kMag / sim.scaledUnits.getLightVelocity();
            return static_cast<scalar_X>(phaseSpeed);
        }

        template<typename T_UserProfile>
        struct GetPhaseSpeed
        {
            HOST_INLINE scalar_X operator()() const
            {
                using Functor = FunctorInjectedE<T_UserProfile>;
                using Dimless = typename Functor::Dimless;
                return wavePhaseSpeed<Dimless>();
            }
        };
    }

    template<typename T_UserProfile>
    HOST_INLINE scalar_X getPhaseSpeed()
    {
        return detail::GetPhaseSpeed<T_UserProfile>{}();
    }

}
