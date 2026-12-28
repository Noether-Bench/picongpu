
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
                struct FlatWavefront
                {
                    HOST_INLINE static std::string getName()
                    {
                        return "FlatWavefront";
                    }
                };

                namespace detail
                {
                    template<typename T_Settings>
                    struct FlatWavefrontScaled : public ScaledProfileSettings<T_Settings>
                    {
                        using Params = T_Settings;

                        using Base = ScaledProfileSettings<T_Settings>;

                        static constexpr scalar_X PLATEAU_TIME
                            = static_cast<scalar_X>(Params::PLATEAU_TIME_SI / sim.unit.time());
                    };

                    template<typename T_Settings>
                    struct FlatWavefrontFunctorInjectedE
                        : public FlatWavefrontScaled<T_Settings>
                        , public injectedFieldModule::detail::BaseFactorizedFunctorElectric<T_Settings>
                    {
                    public:
                        using Dimless = FlatWavefrontScaled<T_Settings>;

                        using Base = injectedFieldModule::detail::BaseFactorizedFunctorElectric<T_Settings>;

                        HOST_INLINE FlatWavefrontFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                            : Base(currentStep, siFieldUnits)
                        {
                        }

                        HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                        {
                            return Base::operator()(*this, gridPositionCells);
                        }

                        HOST_DEVICE_INLINE scalar_X getTemporalProfile(scalar_X const time, scalar_X const phaseAngle) const
                        {
                            auto envelope = Dimless::PEAK_E_FIELD;
                            auto const mue = Dimless::RAMP_FACTOR * Dimless::ENVELOPE_DURATION;
                            auto const tau = Dimless::ENVELOPE_DURATION * math::sqrt(2.0_X);
                            auto const chirpScale = Dimless::CARRIER_ANG_FREQ * tau * tau;
                            auto const rampUpEnd = mue;
                            auto const rampDownStart = mue + Dimless::PLATEAU_TIME;
                            auto phaseCorrection = 0.0_X;
                            auto const applyRamp = [&](auto const rampOffset)
                            {
                                auto const exponent = rampOffset / tau;
                                envelope *= math::exp(-0.5_X * exponent * exponent);
                                phaseCorrection = rampOffset / chirpScale;
                            };
                            if(time > rampDownStart)
                                applyRamp(time - rampDownStart);
                            else if(time < rampUpEnd)
                                applyRamp(time - rampUpEnd);

                            auto const oscillationTime = time - rampUpEnd;
                            auto const phase = Dimless::CARRIER_ANG_FREQ * oscillationTime + Dimless::INITIAL_PHASE + phaseAngle;
                            return (math::sin(phase) + math::cos(phase) * phaseCorrection) * envelope;
                        }

                        HOST_DEVICE_INLINE scalar_X getTransverseProfile(vecD_X const& gridPositionCells) const
                        {
                            return 1.0_X;
                        }
                    };
                }
            }

            namespace traits::detail
            {
                template<typename T_Settings>
                struct GetFunctorInjectedE<profiles::FlatWavefront<T_Settings>>
                {
                    using type = profiles::detail::FlatWavefrontFunctorInjectedE<T_Settings>;
                };

                template<typename T_Settings>
                struct GetFunctorInjectedB<profiles::FlatWavefront<T_Settings>>
                {
                    using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                        typename GetFunctorInjectedE<profiles::FlatWavefront<T_Settings>>::type>;
                };
            }
        }
    }
}
