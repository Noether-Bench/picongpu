

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/TiltWaveMagneticField_impl.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/TiltWaveElectricField_impl.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/DelayEstimator_SI_impl.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/TiltPulseTight.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/computeSamplePos_SI_impl.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/mappings/simulation/GridPartition.hpp>
#include <acclib/math/Complex.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim::templates::tightTiltPulse
{
    template<typename T_GridQuantity>
    HOST_INLINE TiltPulseTight<T_GridQuantity>::TiltPulseTight(
        scalar_64 const focal_pos_SI,
        scalar_64 const carrier_wavelength_SI,
        scalar_64 const pulse_duration_SI,
        scalar_64 const waist_x_SI,
        scalar_64 const phi,
        scalar_64 const vel_ratio,
        scalar_64 const user_delay_SI,
        bool const auto_delay,
        scalar_64 const focus_z_shift_SI,
        scalar_64 const beamPolarizationAngle)
        : halfGlobalSize(Environment<spatialDims>::get().GridPartition().getGlobalRegion().size / 2)
        , focal_pos_SI(focal_pos_SI)
        , carrier_wavelength_SI(carrier_wavelength_SI)
        , pulse_duration_SI(pulse_duration_SI)
        , waist_x_SI(waist_x_SI)
        , phi(phi)
        , phiSign(phi < 0.0_X ? scalar_X(-1.0) : scalar_X(+1.0))
        , vel_ratio(vel_ratio)
        , user_delay_SI(user_delay_SI)
        , focus_z_shift_SI(focus_z_shift_SI)
        , dt(sim.si.getStepSize())
        , meters_per_code_length(sim.unit.length())
        , auto_delay(auto_delay)
        , initialTimeShift(
              detail::estimateDelay_SI(
                  halfGlobalSize,
                  pulse_duration_SI,
                  focal_pos_SI,
                  phi,
                  vel_ratio,
                  auto_delay,
                  user_delay_SI))
        , beamPolarizationAngle(beamPolarizationAngle)
        , I(complex_pulse(0, 1))
        , basicTILTWAVETerms(computeBasicTerms(phi, vel_ratio, carrier_wavelength_SI, pulse_duration_SI, waist_x_SI))
        , trigTerms(computeTrigTerms(basicTILTWAVETerms, beamPolarizationAngle))
    {
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE vec3_X TiltPulseTight<T_GridQuantity>::getTILTWAVEField_Normalized(
        acclib::math::Vector<vecD_64, detail::fieldComponentCount> const& samplePos_SI,
        scalar_64 const time) const
    {
        if constexpr(spatialDims == AXES3)
        {
            return precisionConvert<scalar_X>(float3_Field(
                calcTILTWAVEFieldX(samplePos_SI[0], time),
                calcTILTWAVEFieldY(samplePos_SI[1], time),
                calcTILTWAVEFieldZ(samplePos_SI[2], time)));
        }
        if constexpr(spatialDims == AXES2)
        {
            using PosBatch = acclib::math::Vector<vec3_64, detail::fieldComponentCount>;
            PosBatch pos(PosBatch::create(vec3_64::create(0.0)));
            for(uint32_t k = 0; k < detail::fieldComponentCount; ++k)
            {
                for(uint32_t i = 0; i < spatialDims; ++i)
                {
                    pos[k][i + 1] = samplePos_SI[k][i];
                }
            }
            return precisionConvert<scalar_X>(
                float3_Field(calcTILTWAVEFieldX(pos[0], time), calcTILTWAVEFieldY(pos[1], time), calcTILTWAVEFieldZ(pos[2], time)));
        }
        else
            return vec3_X::create(NAN);
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE vec3_X
    TiltPulseTight<T_GridQuantity>::operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const
    {
        traits::FieldStagger<fields::StaggeredCell, T_GridQuantity> const staggerPos;
        return sampleField(precisionConvert<scalar_X>(tileCellCoord), staggerPos(), static_cast<scalar_X>(currentStep));
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE vec3_X TiltPulseTight<T_GridQuantity>::operator()(vecD_X const& tileCellCoord, scalar_X const currentStep) const
    {
        acclib::math::Vector<vecD_X, detail::fieldComponentCount> noOffsets;
        for(uint32_t component = 0; component < detail::fieldComponentCount; ++component)
            noOffsets[component] = vecD_X::create(0.0);
        return sampleField(tileCellCoord, noOffsets, currentStep);
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE vec3_X TiltPulseTight<T_GridQuantity>::sampleField(
        vecD_X const& tileCellCoord,
        acclib::math::Vector<vecD_X, detail::fieldComponentCount> const& extraOffsets,
        scalar_X const currentStep) const
    {
        scalar_64 const pulse_time_SI = scalar_64(currentStep) * dt - initialTimeShift;

        detail::PulseFocus const focus{meters_per_code_length, focal_pos_SI, focus_z_shift_SI, static_cast<scalar_X>(phi)};
        acclib::math::Vector<vecD_64, detail::fieldComponentCount> const samplePos_SI
            = detail::computeSamplePos_SI(tileCellCoord, halfGlobalSize, extraOffsets, focus);

        return getTILTWAVEField_Normalized(samplePos_SI, pulse_time_SI);
    }

    template<typename T_GridQuantity>
    template<uint32_t T_componentIdx>
    HOST_DEVICE_INLINE scalar_X TiltPulseTight<T_GridQuantity>::fieldComponentAt(vecD_X const& tileCellCoord, scalar_X const currentStep) const
    {
        if constexpr(spatialDims == AXES3)
        {
            scalar_64 const pulse_time_SI = scalar_64(currentStep) * dt - initialTimeShift;
            acclib::math::Vector<vecD_X, detail::fieldComponentCount> noOffsets;
            for(uint32_t component = 0; component < detail::fieldComponentCount; ++component)
                noOffsets[component] = vecD_X::create(0.0);
            detail::PulseFocus const focus{
                meters_per_code_length,
                focal_pos_SI,
                focus_z_shift_SI,
                static_cast<scalar_X>(phi)};
            acclib::math::Vector<vecD_64, detail::fieldComponentCount> const samplePos_SI
                = detail::computeSamplePos_SI(tileCellCoord, halfGlobalSize, noOffsets, focus);
            auto const pos = vec3_64{
                samplePos_SI[T_componentIdx][0],
                samplePos_SI[T_componentIdx][1],
                samplePos_SI[T_componentIdx][2]};
            if constexpr(T_componentIdx == 0)
                return static_cast<scalar_X>(calcTILTWAVEFieldX(pos, pulse_time_SI));
            else
            {
                if constexpr(T_componentIdx == 1)
                {
                    return static_cast<scalar_X>(calcTILTWAVEFieldY(pos, pulse_time_SI));
                }
                if constexpr(T_componentIdx == 2)
                {
                    return static_cast<scalar_X>(calcTILTWAVEFieldZ(pos, pulse_time_SI));
                }
            }

            return NAN;
        }
        if constexpr(spatialDims != AXES3)
            return (*this)(tileCellCoord, currentStep)[T_componentIdx];
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE std::array<float_pulse, 11u> TiltPulseTight<T_GridQuantity>::computeBasicTerms(
        scalar_64 const& phi,
        scalar_64 const& vel_ratio,
        scalar_64 const& carrier_wavelength_SI,
        scalar_64 const& pulse_duration_SI,
        scalar_64 const& waist_x_SI)
    {
        auto const absTiltAngle = float_pulse(math::abs(phi));

        auto const velRatio = float_pulse(vel_ratio);

        float_pulse sinDouble;
        float_pulse cosDouble;
        math::sincos(absTiltAngle, sinDouble, cosDouble);
        float_pulse const tanFrontAngle = (float_pulse(1.0) - velRatio * cosDouble) / (velRatio * sinDouble);

        auto const speedCode = float_pulse(sim.si.getLightVelocity() / sim.unit.speed());
        auto const codeWavelength = float_pulse(carrier_wavelength_SI / sim.unit.length());
        float_pulse const carrierOmega = float_pulse(2.0 * PI) * speedCode / codeWavelength;
        auto const temporalWidth = float_pulse(pulse_duration_SI * 2.0 / sim.unit.time());
        auto const w0 = float_pulse(waist_x_SI / sim.unit.length());
        auto const k = float_pulse(2.0 * PI / codeWavelength);

        return std::array<float_pulse, 11u>{absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k};
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE bool TiltPulseTight<T_GridQuantity>::isOutsideTILTWAVEEnvelope(EnvelopeCoords const& envelopeCoords) const
    {
        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;
        auto const q = tanFrontAngle * (nu * tanFrontAngle - xi * cosDouble / sinDouble);
        auto const chirpParam = float_pulse(-2.0) * q / (carrierOmega * temporalWidth * temporalWidth);

        auto const envelopeWidth = temporalWidth * math::sqrt(float_pulse(1.0) + chirpParam * chirpParam);
        if(math::abs(t - nu - xi) > cutoffSigmas * envelopeWidth)
        {
            return true;
        }
        else
        {
            return false;
        }
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE EnvelopeCoords TiltPulseTight<T_GridQuantity>::toEnvelopeCoords(vec3_64 const& pos, scalar_64 const& time) const
    {
        scalar_64 const stepTime
            = carrier_wavelength_SI / sim.si.getLightVelocity() / (1.0 - vel_ratio * math::cos(precisionConvert<scalar_64>(phi)));
        scalar_64 const stepShiftY = vel_ratio * sim.si.getLightVelocity() * stepTime;
        scalar_64 const periodCount = math::floor(time / stepTime);
        auto const timeInPeriod = float_pulse(time - periodCount * stepTime);
        auto const yInPeriod = float_pulse(pos.y() - periodCount * stepShiftY);

        auto const x = float_pulse(phiSign * pos.x() / sim.unit.length());
        auto const y = float_pulse(yInPeriod / sim.unit.length());
        auto const z = float_pulse(phiSign * pos.z() / sim.unit.length());
        auto const t = float_pulse(timeInPeriod / sim.unit.time());

        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        float_pulse const nu = (y * cosDouble + z * sinDouble) / speedCode;
        float_pulse const xi = (-z * cosDouble + y * sinDouble) * tanFrontAngle / speedCode;

        return EnvelopeCoords{x, y, z, t, nu, xi};
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE std::array<float_pulse, 7u> TiltPulseTight<T_GridQuantity>::computeTrigTerms(
        std::array<float_pulse, 11u> const& basicTILTWAVETerms,
        float_pulse const& beamPolarizationAngle)
    {
        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        float_pulse const frontTangent = math::tan(absTiltAngle);
        float_pulse const cotTilt = float_pulse(1.0) / frontTangent;
        float_pulse const sinPhi_sq = sinDouble * sinDouble;
        float_pulse const cosPhi_sq = cosDouble * cosDouble;
        float_pulse const sinBeamPol = float_pulse(math::sin(beamPolarizationAngle));
        float_pulse const cosBeamPol = float_pulse(math::cos(beamPolarizationAngle));
        float_pulse const sinTwoPhi = math::sin(float_pulse(2.0) * absTiltAngle);

        return std::array<float_pulse, 7u>{frontTangent, cotTilt, sinPhi_sq, cosPhi_sq, sinBeamPol, cosBeamPol, sinTwoPhi};
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE std::tuple<std::array<float_pulse, 6u>, std::array<complex_pulse, 6u>> TiltPulseTight<
        T_GridQuantity>::computeSharedHelpers(EnvelopeCoords const& envelopeCoords) const
    {
        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;

        float_pulse const x2 = x * x;
        float_pulse const pulseLenSq = temporalWidth * temporalWidth;
        float_pulse const twoOverK = float_pulse(2.0) / k;
        float_pulse const w02 = w0 * w0;
        float_pulse const beta0Sq = velRatio * velRatio;
        float_pulse const besselI0Value = math::besselFuncs::i0(k * k * sinDouble * w02 / float_pulse(2.0));

        complex_pulse const Xm = -z - complex_pulse(0, 0.5) * (k * w02);
        complex_pulse const rhoMod = math::sqrt(x2 + math::constPow(Xm, static_cast<uint32_t>(2u)));
        complex_pulse const Xm2 = Xm * Xm;
        complex_pulse const rhoModSq = rhoMod * rhoMod;
        complex_pulse const besselJ0Value = math::besselFuncs::j0(k * sinDouble * rhoMod);
        complex_pulse const besselJ1Value = math::besselFuncs::j1(k * sinDouble * rhoMod);

        return std::make_tuple(
            std::array<float_pulse, 6u>{x2, pulseLenSq, twoOverK, w02, beta0Sq, besselI0Value},
            std::array<complex_pulse, 6u>{Xm, rhoMod, Xm2, rhoModSq, besselJ0Value, besselJ1Value});
    }

    template<typename T_GridQuantity>
    HOST_DEVICE_INLINE complex_pulse TiltPulseTight<T_GridQuantity>::defineTILTWAVEEnvelope(
        EnvelopeCoords const& envelopeCoords,
        std::tuple<std::array<float_pulse, 6u>, std::array<complex_pulse, 6u>> const& sharedHelperTuple) const
    {
        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;
        auto const [frontTangent, cotTilt, sinPhi_sq, cosPhi_sq, sinBeamPol, cosBeamPol, sinTwoPhi] = trigTerms;
        auto const& [realTerms, complexTerms] = sharedHelperTuple;
        auto const [x2, pulseLenSq, twoOverK, w02, beta0Sq, besselI0Value] = realTerms;
        auto const q = tanFrontAngle * (nu * tanFrontAngle - xi * cotTilt);
        complex_pulse const sigma(carrierOmega * pulseLenSq, -float_pulse(2.0) * q);
        float_pulse const u = t - nu - xi;

        return temporalWidth * math::sqrt(carrierOmega / sigma) * math::exp(-carrierOmega * u * u / sigma);
    }
}
