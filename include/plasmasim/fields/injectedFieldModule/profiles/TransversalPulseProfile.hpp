
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/Functors.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                template<typename T_Settings>
                struct TransversalPulseProfile
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "TransversalPulseProfile";
                    }
                };

                namespace detail
                {
                    template<typename T_Settings>
                    struct TransversalPulseScaled : public ScaledTransversalGaussianSettings<T_Settings>
                    {
                        using Params = T_Settings;

                        using Base = ScaledTransversalGaussianSettings<T_Settings>;

                        static constexpr scalar_X PLATEAU_TIME
                            = static_cast<scalar_X>(Params::PLATEAU_TIME_SI / sim.unit.time());

                        static constexpr scalar_X WINDOW_TIME
                            = Params::WINDOW_FACTOR * Base::ENVELOPE_DURATION + PLATEAU_TIME;
                        static constexpr scalar_X rampUpEnd = -0.5_X * PLATEAU_TIME;
                        static constexpr scalar_X rampDownStart = 0.5_X * PLATEAU_TIME;
                    };

                    template<typename T_Settings>
                    struct TransversalPulseFunctorInjectedE
                        : public TransversalPulseScaled<T_Settings>
                        , public injectedFieldModule::detail::BaseFactorizedTransversalGaussianFunctorElectric<T_Settings>
                    {
                        using Dimless = TransversalPulseScaled<T_Settings>;

                        using Base = injectedFieldModule::detail::BaseFactorizedTransversalGaussianFunctorElectric<T_Settings>;

                        HOST_INLINE TransversalPulseFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                            : Base(currentStep, siFieldUnits)
                        {
                        }

                        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                        {
                            return Base::operator()(*this, gridPositionCells);
                        }

                        struct RampedEnvelope
                        {
                            scalar_X level;
                            scalar_X chirp;
                        };

                        HOST_DEVICE_INLINE static void applyRampEdge(scalar_X const edgeOffset, scalar_X const tau, RampedEnvelope& envelope)
                        {
                            auto const exponent = (edgeOffset / Dimless::ENVELOPE_DURATION / math::sqrt(2.0_X));
                            envelope.level *= math::exp(-0.5_X * exponent * exponent);
                            envelope.chirp = edgeOffset / (tau * tau * Dimless::CARRIER_ANG_FREQ);
                        }

                        HOST_DEVICE_INLINE static RampedEnvelope rampedEnvelope(scalar_X const timeFromCenter)
                        {
                            auto const tau = Dimless::ENVELOPE_DURATION * math::sqrt(2.0_X);
                            RampedEnvelope envelope{Dimless::PEAK_E_FIELD, 0.0_X};
                            if(timeFromCenter > Dimless::rampDownStart)
                                applyRampEdge(timeFromCenter - Dimless::rampDownStart, tau, envelope);
                            else if(timeFromCenter < Dimless::rampUpEnd)
                                applyRampEdge(timeFromCenter - Dimless::rampUpEnd, tau, envelope);
                            return envelope;
                        }

                        HOST_DEVICE_INLINE scalar_X getTemporalProfile(scalar_X const time, scalar_X const phaseAngle) const
                        {
                            auto const mue = 0.5_X * Dimless::WINDOW_TIME;
                            auto const timeFromCenter = static_cast<scalar_X>(time) - mue;
                            RampedEnvelope const envelope = rampedEnvelope(timeFromCenter);
                            auto const phase = Dimless::CARRIER_ANG_FREQ * timeFromCenter + Dimless::INITIAL_PHASE + phaseAngle;
                            return (math::sin(phase) + envelope.chirp * math::cos(phase)) * envelope.level;
                        }
                    };
                }
            }

            namespace traits::detail
            {
                template<typename T_Settings>
                struct GetFunctorInjectedE<profiles::TransversalPulseProfile<T_Settings>>
                {
                    using type = profiles::detail::TransversalPulseFunctorInjectedE<T_Settings>;
                };

                template<typename T_Settings>
                struct GetFunctorInjectedB<profiles::TransversalPulseProfile<T_Settings>>
                {
                    using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                        typename GetFunctorInjectedE<profiles::TransversalPulseProfile<T_Settings>>::type>;
                };
            }
        }
    }
}
