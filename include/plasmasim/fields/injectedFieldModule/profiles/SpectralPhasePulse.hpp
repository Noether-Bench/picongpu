
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/Functors.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/math/Complex.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>

namespace plasmasim::fields::injectedFieldModule
{
    namespace profiles
    {
        namespace detail
        {
            template<typename T_Settings>
            struct ScaledSpectralPhasePulse : public ScaledProfileSettings<T_Settings>
            {
                using Params = T_Settings;

                using Base = ScaledProfileSettings<T_Settings>;

                using Params::SPECTRUM_CUTOFF_SIGMAS;

                static constexpr scalar_X W0 = static_cast<scalar_X>(Params::WAIST_SI / sim.unit.length());

                static constexpr scalar_X WAIST_CROSSING_TIME = W0 / sim.scaledUnits.getLightVelocity();

                static constexpr scalar_X focalRange
                    = acclib::math::Pi<scalar_X>::value * W0 * W0 / Base::LASER_WAVELENGTH;

                static constexpr scalar_X WINDOW_TIME = static_cast<scalar_X>(Params::WINDOW_FACTOR) * Base::ENVELOPE_DURATION;

                static constexpr scalar_X SD
                    = static_cast<scalar_X>(Params::SPATIAL_DISPERSION_SI / sim.unit.time() / sim.unit.length());
                static constexpr scalar_X AD = static_cast<scalar_X>(Params::ANGULAR_DISPERSION_SI / sim.unit.time());
                static constexpr scalar_X GDD
                    = static_cast<scalar_X>(Params::SECOND_ORDER_PHASE_SI / sim.unit.time() / sim.unit.time());
                static constexpr scalar_X TOD
                    = static_cast<scalar_X>(Params::THIRD_ORDER_PHASE_SI / sim.unit.time() / sim.unit.time() / sim.unit.time());
            };

            template<typename T_Settings>
            struct SpectralPhasePulseFunctorInjectedE
                : public ScaledSpectralPhasePulse<T_Settings>
                , public injectedFieldModule::detail::BaseFunctorElectric<T_Settings>
            {
                using Dimless = ScaledSpectralPhasePulse<T_Settings>;

                using Base = injectedFieldModule::detail::BaseFunctorElectric<T_Settings>;

                HOST_INLINE SpectralPhasePulseFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : Base(currentStep, siFieldUnits)
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const inPhaseField = getFieldE(0.0_X, gridPositionCells);
                    if constexpr(Dimless::PolarisationMode == PolarisationKind::Linear)
                        return this->getLinearBasisVec() * inPhaseField;
                    else
                    {
                        auto const quadratureField = getFieldE(acclib::math::Pi<scalar_X>::halfPi, gridPositionCells);
                        return this->superposeCircularBasis(quadratureField, inPhaseField);
                    }
                }

            private:
                HOST_DEVICE_INLINE scalar_X taylorWavenumberX(scalar_X const freqOffset) const
                {
                    scalar_X const linearTerm = Dimless::CARRIER_ANG_FREQ * Dimless::AD * freqOffset;
                    scalar_X const quadraticTerm = Dimless::AD * freqOffset * freqOffset;
                    scalar_X const cubicTerm = Dimless::CARRIER_ANG_FREQ / 6.0_X * Dimless::AD * Dimless::AD * Dimless::AD
                                               * freqOffset * freqOffset * freqOffset;
                    return Dimless::WAIST_CROSSING_TIME * (linearTerm + quadraticTerm - cubicTerm);
                }

                struct SpectralLine
                {
                    scalar_X frequency;
                    scalar_X detuning;
                    scalar_X tiltWavenumber;
                    scalar_X centerY;
                };

                HOST_DEVICE_INLINE SpectralLine spectralLine(scalar_X const angularFrequency, scalar_X const x) const
                {
                    SpectralLine line;
                    line.frequency = angularFrequency;
                    line.detuning = angularFrequency - Dimless::CARRIER_ANG_FREQ;
                    line.tiltWavenumber = taylorWavenumberX(line.detuning);
                    line.centerY
                        = Dimless::SD * line.detuning
                          - sim.scaledUnits.getLightVelocity() * line.tiltWavenumber * x
                                / (Dimless::W0 * Dimless::CARRIER_ANG_FREQ);
                    return line;
                }

                struct FocusGeometry
                {
                    vec3_X pos;
                    scalar_X spotRadius;
                    scalar_X focusingGain;
                    scalar_X inverseCurvature;
                    scalar_X gouyPhase;
                };

                HOST_DEVICE_INLINE static FocusGeometry focusGeometry(vec3_X const& pos)
                {
                    scalar_X const spotRadius
                        = Dimless::W0
                          * math::sqrt(
                              1.0_X + (pos[0] / Dimless::focalRange) * (pos[0] / Dimless::focalRange));
                    scalar_X const inverseCurvature
                        = pos[0] / (Dimless::focalRange * Dimless::focalRange + pos[0] * pos[0]);
                    scalar_X const xi = math::atan(pos[0] / Dimless::focalRange);

                    if constexpr(spatialDims == AXES2)
                        return FocusGeometry{pos, spotRadius, math::sqrt(Dimless::W0 / spotRadius), inverseCurvature, 0.5_X * xi};
                    else
                        return FocusGeometry{pos, spotRadius, Dimless::W0 / spotRadius, inverseCurvature, xi};
                }

                HOST_DEVICE_INLINE scalar_X amp(FocusGeometry const& geometry, SpectralLine const& line) const
                {
                    vec3_X const& pos = geometry.pos;
                    scalar_X const freqOffset = line.detuning;
                    scalar_X const center = line.centerY;
                    scalar_X const spotRadius = geometry.spotRadius;

                    scalar_X const spectralEnvelopeExp = -freqOffset * freqOffset * Dimless::ENVELOPE_DURATION * Dimless::ENVELOPE_DURATION;

                    scalar_X const transverseYExponent
                        = -(pos[1] - center) * (pos[1] - center) / (spotRadius * spotRadius);
                    scalar_X const transverseZExponent = -pos[2] * pos[2] / (spotRadius * spotRadius);

                    scalar_X mag = math::exp(spectralEnvelopeExp + transverseYExponent + transverseZExponent);
                    mag *= geometry.focusingGain;

                    constexpr scalar_X pi = acclib::math::Pi<scalar_X>::value;
                    mag *= math::sqrt(pi) * 2.0_X * Dimless::ENVELOPE_DURATION * Dimless::PEAK_E_FIELD;

                    return mag;
                }

                HOST_DEVICE_INLINE scalar_X phi(FocusGeometry const& geometry, SpectralLine const& line, scalar_X const phaseAngle) const
                {
                    vec3_X const& pos = geometry.pos;
                    scalar_X const angularFrequency = line.frequency;
                    scalar_X const freqOffset = line.detuning;
                    scalar_X const alpha = line.tiltWavenumber;
                    scalar_X const center = line.centerY;

                    scalar_X phase
                        = angularFrequency * pos[0] / sim.scaledUnits.getLightVelocity() + 0.5_X * Dimless::GDD * freqOffset * freqOffset
                          + Dimless::TOD / 6.0_X * freqOffset * freqOffset * freqOffset + phaseAngle + Dimless::INITIAL_PHASE;

                    phase += ((pos[1] - center) * (pos[1] - center) + pos[2] * pos[2]) * angularFrequency * 0.5_X
                             * geometry.inverseCurvature / sim.scaledUnits.getLightVelocity();

                    phase
                        -= alpha * pos[1] / Dimless::W0 + 0.25_X * alpha * alpha * pos[0] / Dimless::focalRange;

                    phase -= geometry.gouyPhase;
                    return phase;
                }

                struct ModeRange
                {
                    int first;
                    int last;
                    int halfSamples;
                    scalar_X step;
                };

                HOST_DEVICE_INLINE static ModeRange modeRange()
                {
                    scalar_X raw_sample_count = Dimless::WINDOW_TIME / sim.scaledUnits.getStepSize();
                    int const n = static_cast<int>(raw_sample_count * 0.5_X);

                    scalar_X const spectralStep = acclib::math::Pi<scalar_X>::doubleValue / Dimless::WINDOW_TIME;

                    scalar_X const spectrum_sigma = 1._X / (acclib::math::sqrt(2._X) * Dimless::ENVELOPE_DURATION);

                    int const center_index = static_cast<int>(
                        sim.scaledUnits.getLightVelocity() * Dimless::WINDOW_TIME / Dimless::Base::LASER_WAVELENGTH);

                    int const minIndex = center_index - static_cast<int>(Dimless::SPECTRUM_CUTOFF_SIGMAS * spectrum_sigma / spectralStep);
                    int const maxIndex = 2 * center_index - minIndex;

                    return ModeRange{math::max(minIndex, 1), math::min(maxIndex, n), n, spectralStep};
                }

                HOST_DEVICE_INLINE scalar_X pulseArrivalDelay() const
                {
                    vec3_X const originFocalOffset = this->origin - this->focus;

                    scalar_X const originFocalDistance
                        = acclib::math::dot(originFocalOffset, this->getPropagationAxis());

                    constexpr auto mue = 0.5_X * Dimless::WINDOW_TIME + Dimless::ONSET_TIME_OFFSET;
                    return mue - (originFocalDistance / sim.scaledUnits.getLightVelocity());
                }

                HOST_DEVICE_INLINE scalar_X getFieldE(scalar_X const phaseAngle, vecD_X const& gridPositionCells) const
                {
                    auto const retardedTime = this->getWavefrontTime(gridPositionCells);

                    if(retardedTime < 0.0_X || retardedTime > Dimless::WINDOW_TIME)
                        return 0.0_X;

                    ModeRange const modes = modeRange();
                    FocusGeometry const geometry = focusGeometry(this->getLocalCoords(gridPositionCells));
                    scalar_X const localTime = this->currentSimTime - pulseArrivalDelay();

                    scalar_X E_t = 0.0_X;
                    for(int k = modes.first; k <= modes.last; k++)
                    {
                        SpectralLine const line = spectralLine(static_cast<scalar_X>(k) * modes.step, geometry.pos[0]);
                        scalar_X const modePhase = phi(geometry, line, phaseAngle);
                        scalar_X const modeTimeProduct = line.frequency * localTime;
                        E_t += amp(geometry, line) * acclib::math::cos(modePhase - modeTimeProduct);
                    }

                    return E_t / (sim.scaledUnits.getStepSize() * static_cast<scalar_X>(2 * modes.halfSamples + 1));
                }
            };
        }

        template<typename T_Settings>
        struct SpectralPhasePulse
        {
            HOST_INLINE static std::string getName()
            {
                return "SpectralPhasePulse";
            }
        };
    }

    namespace traits::detail
    {
        template<typename T_Settings>
        struct GetFunctorInjectedE<profiles::SpectralPhasePulse<T_Settings>>
        {
            using type = profiles::detail::SpectralPhasePulseFunctorInjectedE<T_Settings>;
        };

        template<typename T_Settings>
        struct GetFunctorInjectedB<profiles::SpectralPhasePulse<T_Settings>>
        {
            using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                typename GetFunctorInjectedE<profiles::SpectralPhasePulse<T_Settings>>::type>;
        };
    }
}
