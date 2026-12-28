
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/Functors.hpp"

#include <cstdint>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                template<typename T_Settings>
                struct SineRamp
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "SineRamp";
                    }
                };

                namespace detail
                {
                    template<typename T_Settings>
                    struct SineRampScaled : public ScaledTransversalGaussianSettings<T_Settings>
                    {
                        using Params = T_Settings;

                        using Base = ScaledTransversalGaussianSettings<T_Settings>;

                        static constexpr scalar_X WINDOW_TIME
                            = static_cast<scalar_X>(Params::ENVELOPE_DURATION_SI / sim.unit.time());
                    };

                    template<typename T_Settings>
                    struct SineRampFunctorInjectedE
                        : public SineRampScaled<T_Settings>
                        , public injectedFieldModule::detail::BaseFactorizedTransversalGaussianFunctorElectric<T_Settings>
                    {
                        using Dimless = SineRampScaled<T_Settings>;

                        using Base = injectedFieldModule::detail::BaseFactorizedTransversalGaussianFunctorElectric<T_Settings>;

                        HOST_INLINE SineRampFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                            : Base(currentStep, siFieldUnits)
                        {
                        }

                        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                        {
                            return Base::operator()(*this, gridPositionCells);
                        }

                        HOST_DEVICE_INLINE scalar_X getTemporalProfile(scalar_X const time, scalar_X const phaseAngle) const
                        {
                            scalar_X const rampDuration = 0.5_X * Dimless::ENVELOPE_DURATION;
                            scalar_X const tau = time / rampDuration;
                            auto const phase
                                = Dimless::CARRIER_ANG_FREQ * (time - rampDuration) + Dimless::INITIAL_PHASE + phaseAngle;
                            auto const fieldAmplitude = Dimless::PEAK_E_FIELD * smoothRamp(tau);
                            return math::sin(phase) * fieldAmplitude;
                        }

                    private:
                        HOST_DEVICE_INLINE static scalar_X smoothRamp(scalar_X const tau)
                        {
                            auto result = 0.0_X;
                            if(tau >= 0.0_X && tau <= 1.0_X)
                                result = tau * tau * tau * (10.0_X - 15.0_X * tau + 6.0_X * tau * tau);
                            else if(tau > 1.0_X && tau <= 2.0_X)
                                result = (2.0_X - tau) * (2.0_X - tau) * (2.0_X - tau)
                                         * (4.0_X - 9.0_X * tau + 6.0_X * tau * tau);
                            return result;
                        }
                    };
                }
            }

            namespace traits::detail
            {
                template<typename T_Settings>
                struct GetFunctorInjectedE<profiles::SineRamp<T_Settings>>
                {
                    using type = profiles::detail::SineRampFunctorInjectedE<T_Settings>;
                };

                template<typename T_Settings>
                struct GetFunctorInjectedB<profiles::SineRamp<T_Settings>>
                {
                    using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                        typename GetFunctorInjectedE<profiles::SineRamp<T_Settings>>::type>;
                };
            }
        }
    }
}
