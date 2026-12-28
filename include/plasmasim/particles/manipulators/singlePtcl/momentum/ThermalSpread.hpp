
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/functor/User.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"
#include "plasmasim/dimless/precision_scaled.hpp"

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
                    namespace detail
                    {
                        template<typename T_ValueOp>
                        struct ThermalSpreadImpl : private T_ValueOp
                        {
                            template<typename T_ParticleRef, typename T_ThermalValue, typename T_GaussianRng>
                            HOST_DEVICE_INLINE void operator()(
                                T_ParticleRef& particle,
                                T_ThermalValue tempInKeV,
                                T_GaussianRng& gaussianRng) const
                            {
                                auto const standardDeviation = momentumSpread(particle, tempInKeV);
                                vec3_X const mom
                                    = vec3_X(gaussianRng(), gaussianRng(), gaussianRng())
                                      * standardDeviation;
                                T_ValueOp::operator()(particle[momentum_], mom);
                            }

                        private:
                            template<typename T_ParticleRef, typename T_ThermalValue>
                            HOST_DEVICE_INLINE static auto momentumSpread(T_ParticleRef& particle, T_ThermalValue tempInKeV)
                            {
                                auto const energyScale = tempInKeV * sim.scaledUnits.conv().electronVoltToJoule<scalar_X>(1.0e3);
                                scalar_X const particleWeight = particle[weighting_];
                                auto const weightedEnergy = particleWeight * energyScale;
                                scalar_X const weightedMass
                                    = plasmasim::traits::attribute::particleMassOf(particleWeight, particle);
                                return precisionConvert<scalar_X>(
                                    math::sqrt(precisionConvert<rootFn_X>(weightedEnergy * weightedMass)));
                            }
                        };

                    }

                    template<typename T_ParamHolder, typename T_ValueOp>
                    struct ThermalSpread : public detail::ThermalSpreadImpl<T_ValueOp>
                    {
                        using Base = detail::ThermalSpreadImpl<T_ValueOp>;

                        template<typename T_GaussianRng, typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_GaussianRng& gaussianRng, T_ParticleRef& particle)
                        {
                            Base::operator()(particle, T_ParamHolder::temperature, gaussianRng);
                        }
                    };

                    template<typename T_ThermalSpec, typename T_ValueOp>
                    struct FreeThermalSpread
                        : public detail::ThermalSpreadImpl<T_ValueOp>
                        , public particles::functor::User<T_ThermalSpec>
                    {
                        using Base = detail::ThermalSpreadImpl<T_ValueOp>;

                        using CustomFunctor = particles::functor::User<T_ThermalSpec>;

                        FreeThermalSpread(uint32_t const currentStep, IdCounter idCounter)
                            : CustomFunctor(currentStep, idCounter)
                        {
                        }

                        template<typename T_GaussianRng, typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(
                            NdVector<spatialDims> const& absoluteCellOffset,
                            T_GaussianRng& gaussianRng,
                            T_ParticleRef& particle)
                        {
                            auto const metersPerCodeLength = sim.unit.length();
                            auto const cellExtent_SI = precisionConvert<scalar_64>(sim.scaledUnits.getCellExtent()) * metersPerCodeLength;
                            auto const cellCenter_SI = positionInSI(absoluteCellOffset, particle, cellExtent_SI);
                            auto const tempInKeV = CustomFunctor::operator()(cellCenter_SI, cellExtent_SI);
                            Base::operator()(particle, tempInKeV, gaussianRng);
                        }

                    private:
                        template<typename T_ParticleRef, typename T_CellExtent>
                        HOST_DEVICE_INLINE static auto positionInSI(
                            NdVector<spatialDims> const& absoluteCellOffset,
                            T_ParticleRef& particle,
                            T_CellExtent const& cellExtent_SI)
                        {
                            return (precisionConvert<scalar_64>(absoluteCellOffset)
                                    + precisionConvert<scalar_64>(particle[position_]))
                                   * cellExtent_SI.template shrink<spatialDims>();
                        }
                    };

                }
            }
        }
    }
}
