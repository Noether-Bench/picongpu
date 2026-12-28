
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

namespace plasmasim::particles::manipulators::singlePtcl::acc
{
    namespace detail
    {
        template<typename T_ValueOp>
        struct RelativisticMaxwellImpl : private T_ValueOp
        {
            template<typename T_OpenIntervalRng, typename T_ParticleRef, typename T_TemperatureKeV>
            HOST_DEVICE_INLINE void operator()(
                T_OpenIntervalRng& openIntervalRng,
                T_ParticleRef& particle,
                T_TemperatureKeV tempInKeV) const
            {
                scalar_X const energyScale = (tempInKeV * sim.si.conv().electronVoltToJoule(1.0e3)) / sim.unit.energyScale();

                scalar_X const particleWeight = particle[weighting_];
                scalar_X const weightedMass = plasmasim::traits::attribute::particleMassOf(particleWeight, particle);
                scalar_X const mass = weightedMass / particleWeight;
                scalar_X const theta = energyScale / (mass * sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity());

                scalar_X x1, x2, x3, x4, u, nu;
                bool rejected = true;
                while(rejected)
                {
                    x1 = openIntervalRng();
                    x2 = openIntervalRng();
                    x3 = openIntervalRng();

                    u = (-1._X) * theta * math::log(x1 * x2 * x3);

                    x4 = openIntervalRng();
                    nu = (-1._X) * theta * math::log(x1 * x2 * x3 * x4);

                    if(nu * nu - u * u > 1._X)
                    {
                        rejected = false;
                    }
                }

                scalar_X momMagnitude = u * particleWeight * mass;
                scalar_X y1 = openIntervalRng();
                scalar_X y2 = openIntervalRng();

                scalar_X sinPhase;
                scalar_X cosPhase;
                math::sincos(precisionConvert<scalar_X>(2._X * PI * y2), sinPhase, cosPhase);

                auto mom = vec3_X(
                    momMagnitude * (2._X * y1 - 1._X),
                    2._X * momMagnitude * math::sqrt(y1 * (1._X - y1)) * cosPhase,
                    2._X * momMagnitude * math::sqrt(y1 * (1._X - y1)) * sinPhase);

                T_ValueOp::operator()(particle[momentum_], mom);
            }
        };

    }

    template<typename T_ParamHolder, typename T_ValueOp>
    struct RelativisticMaxwell : public detail::RelativisticMaxwellImpl<T_ValueOp>
    {
        using Base = detail::RelativisticMaxwellImpl<T_ValueOp>;

        template<typename T_UnitIntervalRng, typename T_ParticleRef>
        HOST_DEVICE_INLINE void operator()(T_UnitIntervalRng& unitIntervalRng, T_ParticleRef& particle)
        {
            auto const tempInKeV = T_ParamHolder::temperature;
            Base::operator()(unitIntervalRng, particle, tempInKeV);
        }
    };

    template<typename T_RelativisticSpec, typename T_ValueOp>
    struct FreeRelativisticMaxwell
        : public detail::RelativisticMaxwellImpl<T_ValueOp>
        , public particles::functor::User<T_RelativisticSpec>
    {
        using Base = detail::RelativisticMaxwellImpl<T_ValueOp>;

        using CustomFunctor = particles::functor::User<T_RelativisticSpec>;

        FreeRelativisticMaxwell(uint32_t const currentStep, IdCounter idCounter) : CustomFunctor(currentStep, idCounter)
        {
        }

        template<typename T_UnitIntervalRng, typename T_ParticleRef>
        HOST_DEVICE_INLINE void operator()(
            NdVector<spatialDims> const& absoluteCellOffset,
            T_UnitIntervalRng& unitIntervalRng,
            T_ParticleRef& particle)
        {
            auto const metersPerCodeLength = sim.unit.length();
            auto const cellExtent_SI = precisionConvert<scalar_64>(sim.scaledUnits.getCellExtent()) * metersPerCodeLength;
            auto const cellCenter_SI
                = (precisionConvert<scalar_64>(absoluteCellOffset) + precisionConvert<scalar_64>(particle[position_]))
                  * cellExtent_SI.shrink<spatialDims>();
            auto const tempInKeV = CustomFunctor::operator()(cellCenter_SI, cellExtent_SI);
            Base::operator()(unitIntervalRng, particle, tempInKeV);
        }
    };
}
