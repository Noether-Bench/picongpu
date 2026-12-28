
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/Functors.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"

#include <acclib/algorithms/math/Constants.hpp>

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
            template<typename T_Settings, typename T_EnableCheck = void>
            struct FocusParamScaled
            {
                static constexpr scalar_64 WAIST_AXIS_1 = static_cast<scalar_X>(T_Settings::WAIST_AXIS_1_SI / sim.unit.length());
                static constexpr scalar_64 WAIST_AXIS_2 = static_cast<scalar_X>(T_Settings::WAIST_AXIS_2_SI / sim.unit.length());
            };

            template<typename T_Settings>
            using HasWaist_SI = std::void_t<decltype(T_Settings::WAIST_SI)>;

            template<typename T_Settings>
            struct FocusParamScaled<T_Settings, HasWaist_SI<T_Settings>>
            {
                static constexpr scalar_64 WAIST_AXIS_1 = static_cast<scalar_X>(T_Settings::WAIST_SI / sim.unit.length());
                static constexpr scalar_64 WAIST_AXIS_2 = WAIST_AXIS_1;
            };

            template<typename T_Settings>
            struct BeamPulseScaled
                : public ScaledProfileSettings<T_Settings>
                , public FocusParamScaled<T_Settings>
            {
                using Params = T_Settings;

                using Base = ScaledProfileSettings<T_Settings>;

                using FocusScaled = FocusParamScaled<T_Settings>;

                static constexpr scalar_X focalRange_AXIS_1
                    = acclib::math::Pi<scalar_X>::value * FocusScaled::WAIST_AXIS_1 * FocusScaled::WAIST_AXIS_1 / Base::LASER_WAVELENGTH;
                static constexpr scalar_X focalRange_AXIS_2
                    = acclib::math::Pi<scalar_X>::value * FocusScaled::WAIST_AXIS_2 * FocusScaled::WAIST_AXIS_2 / Base::LASER_WAVELENGTH;
            };

            template<typename T_Settings, typename T_TemporalEnvelope>
            struct BeamPulseFunctorInjectedE
                : public BeamPulseScaled<T_Settings>
                , public injectedFieldModule::detail::BaseFunctorElectric<T_Settings>
            {
                using Dimless = BeamPulseScaled<T_Settings>;
                using TemporalEnvelope = T_TemporalEnvelope;

                using Base = injectedFieldModule::detail::BaseFunctorElectric<T_Settings>;

                HOST_INLINE BeamPulseFunctorInjectedE(scalar_X const currentStep, vec3_64 const siFieldUnits)
                    : Base(currentStep, siFieldUnits)
                    , laguerre_weight_sum(getLaguerreWeightSum())
                {
                    ACCLIB_VERIFY_MSG(
                        math::abs(laguerre_weight_sum) > std::numeric_limits<scalar_X>::epsilon(),
                        "Sum of laguerreAmplitudes can not be 0.");
                }

                HOST_INLINE static scalar_X getLaguerreWeightSum()
                {
                    scalar_X value = 0.0_X;
                    for(uint32_t m = 0; m < Dimless::laguerreAmplitudes.size(); ++m)
                        value += Dimless::laguerreAmplitudes[m];

                    return value;
                }

 \

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    auto const fieldWithLag = [&](scalar_X const phaseLag) { return sampleField(phaseLag, gridPositionCells); };
                    if(Dimless::PolarisationMode != PolarisationKind::Linear)
                        return this->superposeCircularBasis(
                            fieldWithLag(acclib::math::Pi<scalar_X>::halfPi),
                            fieldWithLag(0.0_X));
                    return this->getLinearBasisVec() * fieldWithLag(0.0_X);
                }

            private:
                HOST_DEVICE_INLINE scalar_X sampleField(scalar_X const phaseAngle, vecD_X const& gridPositionCells) const
                {
                    auto const time = this->currentSimTime;
                    scalar_X const arrivalDelay = getFocusArrivalDelay();

                    vec3_X localPosition = this->getLocalCoords(gridPositionCells);

                    auto const focusAxis1 = getFocusTerms<1u>(localPosition[0]);
                    scalar_X const spotRadius_AXIS_1 = focusAxis1.spotRadius;

                    scalar_X axialPhaseShift = .5_X * math::atan(focusAxis1.depthRatio);
                    scalar_X localTime = time - arrivalDelay - localPosition[0] / sim.scaledUnits.getLightVelocity()
                                             - localPosition[1] * localPosition[1] * focusAxis1.invCurvature
                                                   / (2._X * sim.scaledUnits.getLightVelocity());

                    auto transverseExponent
                        = -localPosition[1] * localPosition[1] / (spotRadius_AXIS_1 * spotRadius_AXIS_1);

                    auto amplitudePrefactor = Dimless::PEAK_E_FIELD / math::sqrt(focusAxis1.beamExpansion);

                    if constexpr(spatialDims == AXES3)
                    {
                        auto const focusAxis2 = getFocusTerms<2u>(localPosition[0]);

                        axialPhaseShift += .5_X * math::atan(focusAxis2.depthRatio);
                        localTime -= localPosition[2] * localPosition[2] * focusAxis2.invCurvature
                                          / (2._X * sim.scaledUnits.getLightVelocity());
                        transverseExponent -= localPosition[2] * localPosition[2] / (focusAxis2.spotRadius * focusAxis2.spotRadius);
                        amplitudePrefactor /= math::sqrt(focusAxis2.beamExpansion);
                    }

                    auto const phase = Dimless::CARRIER_ANG_FREQ * localTime + axialPhaseShift + Dimless::INITIAL_PHASE + phaseAngle;
                    auto const temporalField = TemporalEnvelope::envelopeAt(localTime);
                    auto const laguerre = superposeLaguerreModes(phase, axialPhaseShift, localPosition, spotRadius_AXIS_1);

                    auto spatialField = amplitudePrefactor * math::exp(transverseExponent) * laguerre;
                    return spatialField * temporalField;
                }

                //! beam geometry along one transverse axis at a distance from the focal plane
                struct FocusTerms
                {
                    scalar_X depthRatio;
                    scalar_X beamExpansion;
                    scalar_X spotRadius;
                    scalar_X invCurvature;
                };

                template<uint32_t T_transverseAxis>
                HOST_DEVICE_INLINE static FocusTerms getFocusTerms(scalar_X const axialDistance)
                {
                    constexpr auto focalRange
                        = (T_transverseAxis == 1u) ? Dimless::focalRange_AXIS_1 : Dimless::focalRange_AXIS_2;
                    constexpr auto focalWidth = (T_transverseAxis == 1u) ? Dimless::WAIST_AXIS_1 : Dimless::WAIST_AXIS_2;

                    FocusTerms terms;
                    terms.depthRatio = axialDistance / focalRange;
                    terms.beamExpansion = math::sqrt(1._X + terms.depthRatio * terms.depthRatio);
                    terms.spotRadius = focalWidth * terms.beamExpansion;
                    terms.invCurvature = axialDistance / (axialDistance * axialDistance + focalRange * focalRange);
                    return terms;
                }

                //! delay between the start of the pulse and its arrival in the focus, as seen from the origin
                HOST_DEVICE_INLINE scalar_X getFocusArrivalDelay() const
                {
                    vec3_X const originFocalOffset = this->origin - this->focus;

                    scalar_X const originFocalDistance
                        = acclib::math::dot(originFocalOffset, this->getPropagationAxis());

                    constexpr auto mue = TemporalEnvelope::TIME_CENTER + Dimless::ONSET_TIME_OFFSET;
                    return mue - (originFocalDistance / sim.scaledUnits.getLightVelocity());
                }

                HOST_DEVICE_INLINE scalar_X superposeLaguerreModes(
                    scalar_X const phase,
                    scalar_X const axialPhaseShift,
                    vec3_X const& localPosition,
                    scalar_X const spotRadius_AXIS_1) const
                {
                    constexpr auto laguerreAmplitudes = Dimless::laguerreAmplitudes;
                    constexpr auto laguerrePhaseShifts = Dimless::laguerrePhaseShifts;
                    auto laguerre = laguerreAmplitudes[0] * math::cos(phase + laguerrePhaseShifts[0]);

                    if constexpr(laguerreAmplitudes.dim > uint32_t(1) && spatialDims == AXES3)
                    {
                        static_assert(
                            Dimless::WAIST_AXIS_1 - Dimless::WAIST_AXIS_2 < std::numeric_limits<scalar_X>::epsilon(),
                            "FocusScaled sizes of the BeamPulse must be equal along the transverse axes when using "
                            "Laguerre modes!");

                        auto transverseMask = vec3_X::create(1.0_X);
                        transverseMask[0] = 0.0_X;
                        auto const transverseRadiusSq = acclib::math::euclideanNormSq(localPosition * transverseMask);
                        auto const normRadiusSq = transverseRadiusSq / (spotRadius_AXIS_1 * spotRadius_AXIS_1);
                        auto const laguerreArgument = 2.0_X * normRadiusSq;

                        for(uint32_t m = 1; m < laguerreAmplitudes.size(); ++m)
                        {
                            laguerre += laguerreAmplitudes[m] * evalLaguerre(laguerreArgument, m)
                                        * math::cos(phase + 2._X * scalar_X(m) * axialPhaseShift + laguerrePhaseShifts[m]);
                        }
                        laguerre /= laguerre_weight_sum;
                    }
                    return laguerre;
                }

                HOST_DEVICE_INLINE scalar_X evalLaguerre(scalar_X const x, uint32_t const n) const
                {
                    if(n == 0)
                        return 1.0_X;
                    scalar_X recurrence[2] = {1.0_X, 1.0_X - x};
                    for(uint32_t k = 1u; k < n; ++k)
                    {
                        scalar_X const laguerreNext
                            = ((2.0_X * scalar_X(k) + 1.0_X - x) * recurrence[1] - scalar_X(k) * recurrence[0])
                              / scalar_X(k + 1u);
                        recurrence[0] = recurrence[1];
                        recurrence[1] = laguerreNext;
                    }
                    return recurrence[1];
                }

                scalar_X const laguerre_weight_sum;
            };
        }

        template<typename T_EnvelopeFunctor>
        struct CustomEnvelope
        {
            static constexpr scalar_X TIME_CENTER = 0.0_X;

            HOST_DEVICE_INLINE static scalar_X envelopeAt(scalar_X const time)
            {
                auto const timeSI = time * sim.unit.time();
                T_EnvelopeFunctor userEnvelope{};
                return userEnvelope(timeSI);
            }

            HOST_INLINE static std::string getName()
            {
                return "CustomEnvelope";
            }
        };

        template<typename T_LogParam>
        struct BeamPulseEnvelope : public detail::ScaledProfileSettings<T_LogParam>
        {
            using Base = typename detail::ScaledProfileSettings<T_LogParam>;
            using Dimless = detail::ScaledProfileSettings<T_LogParam>;

            static constexpr scalar_X TIME_CENTER = 0.5_X * Base::WINDOW_FACTOR * Base::ENVELOPE_DURATION;
            static constexpr scalar_X GAUSSIAN_WIDTH = 2.0_X * Dimless::ENVELOPE_DURATION;

            HOST_DEVICE_INLINE static scalar_X envelopeAt(scalar_X const time)
            {
                return gaussianFalloff(time / GAUSSIAN_WIDTH);
            }

            HOST_DEVICE_INLINE static scalar_X gaussianFalloff(scalar_X const scaledTime)
            {
                return math::exp(-scaledTime * scaledTime);
            }

            HOST_INLINE static std::string getName()
            {
                return "BeamPulse";
            }
        };

        template<typename T_Settings, typename T_TemporalEnvelope>
        struct BeamPulse
        {
            using TemporalEnvelope = T_TemporalEnvelope;

            HOST_INLINE static std::string getName()
            {
                std::string name = "GaussianPulse_with_" + TemporalEnvelope::getName();
                return name;
            }
        };

    }

    namespace traits::detail
    {
        template<typename T_Settings, typename T_TemporalEnvelope>
        struct GetFunctorInjectedE<profiles::BeamPulse<T_Settings, T_TemporalEnvelope>>
        {
            using type = profiles::detail::BeamPulseFunctorInjectedE<T_Settings, T_TemporalEnvelope>;
        };

        template<typename T_Settings, typename T_TemporalEnvelope>
        struct GetFunctorInjectedB<profiles::BeamPulse<T_Settings, T_TemporalEnvelope>>
        {
            using type = injectedFieldModule::detail::ApproximateInjectedMagnetic<
                typename GetFunctorInjectedE<profiles::BeamPulse<T_Settings, T_TemporalEnvelope>>::type>;
        };
    }
}
