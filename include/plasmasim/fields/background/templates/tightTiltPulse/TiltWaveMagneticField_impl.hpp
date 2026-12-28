

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/TiltPulseTight.hpp"

#include <acclib/math/Complex.hpp>
#include <acclib/types.hpp>

namespace plasmasim::templates::tightTiltPulse
{
    using TiltWaveMagneticField = TiltPulseTight<MagneticField>;

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveMagneticField::calcTILTWAVEFieldX(vec3_64 const& pos, scalar_64 const time) const
    {
        auto const envelopeCoords = toEnvelopeCoords(pos, time);

        if(isOutsideTILTWAVEEnvelope(envelopeCoords))
            return float_pulse(0.0);

        auto const sharedHelperTuple = computeSharedHelpers(envelopeCoords);

        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;
        auto const [frontTangent, cotTilt, sinPhi_sq, cosPhi_sq, sinBeamPol, cosBeamPol, sinTwoPhi] = trigTerms;
        auto const [realTerms, complexTerms] = sharedHelperTuple;
        auto const [x2, pulseLenSq, twoOverK, w02, beta0Sq, besselI0Value] = realTerms;
        auto const [Xm, rhoMod, Xm2, rhoModSq, besselJ0Value, besselJ1Value] = complexTerms;

        auto const envelopeAmp = defineTILTWAVEEnvelope(envelopeCoords, sharedHelperTuple);

        complex_pulse const result
            = (complex_pulse(0, -0.25) * math::exp(I * (carrierOmega * t - k * y * cosDouble)) * envelopeAmp
               * (k * rhoMod * besselJ0Value
                      * (cosBeamPol * (-rhoModSq + x2 + x * cosDouble * Xm) * sinPhi_sq
                         - sinBeamPol * (rhoModSq + rhoModSq * cosPhi_sq - x2 * sinPhi_sq + x * cosDouble * sinPhi_sq * Xm))
                  + besselJ1Value
                        * (cosBeamPol * sinDouble
                               * (rhoModSq - float_pulse(2.0) * x2 + I * Xm * rhoModSq * (k * sinDouble)
                                  + x * cosDouble * (float_pulse(-2.0) * Xm - I * rhoModSq * (k * sinDouble)))
                           + sinBeamPol
                                 * ((rhoModSq - float_pulse(2.0) * x2) * sinDouble
                                    + I * rhoModSq * (-Xm + x * cosDouble) * (k * sinPhi_sq) + x * sinTwoPhi * Xm)))
               * twoOverK)
              / (speedCode * besselI0Value * rhoMod * rhoModSq);

        return phiSign * result.real() / sim.unit.speed();
    }

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveMagneticField::calcTILTWAVEFieldY(vec3_64 const& pos, scalar_64 const time) const
    {
        auto const envelopeCoords = toEnvelopeCoords(pos, time);

        if(isOutsideTILTWAVEEnvelope(envelopeCoords))
            return float_pulse(0.0);

        auto const sharedHelperTuple = computeSharedHelpers(envelopeCoords);

        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;
        auto const [frontTangent, cotTilt, sinPhi_sq, cosPhi_sq, sinBeamPol, cosBeamPol, sinTwoPhi] = trigTerms;
        auto const [realTerms, complexTerms] = sharedHelperTuple;
        auto const [x2, pulseLenSq, twoOverK, w02, beta0Sq, besselI0Value] = realTerms;
        auto const [Xm, rhoMod, Xm2, rhoModSq, besselJ0Value, besselJ1Value] = complexTerms;

        auto const envelopeAmp = defineTILTWAVEEnvelope(envelopeCoords, sharedHelperTuple);

        complex_pulse const result = (math::exp(I * (carrierOmega * t - k * y * cosDouble)) * envelopeAmp * (k * sinDouble)
                                  * (-(besselJ1Value
                                       * (cosBeamPol * (float_pulse(1.0) + cosPhi_sq) * Xm
                                          + (Xm + float_pulse(2.0) * x * cosDouble - Xm * cosPhi_sq) * sinBeamPol))
                                     + I * rhoMod * besselJ0Value * (cosBeamPol - sinBeamPol) * sinPhi_sq)
                                  * twoOverK)
                                 / (float_pulse(4.0) * speedCode * besselI0Value * rhoMod);

        return result.real() / sim.unit.speed();
    }

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveMagneticField::calcTILTWAVEFieldZ(vec3_64 const& pos, scalar_64 const time) const
    {
        auto const envelopeCoords = toEnvelopeCoords(pos, time);

        if(isOutsideTILTWAVEEnvelope(envelopeCoords))
            return float_pulse(0.0);

        auto const sharedHelperTuple = computeSharedHelpers(envelopeCoords);

        auto const [absTiltAngle, sinDouble, cosDouble, velRatio, tanFrontAngle, speedCode, codeWavelength, carrierOmega, temporalWidth, w0, k]
            = basicTILTWAVETerms;
        auto const [x, y, z, t, nu, xi] = envelopeCoords;
        auto const [frontTangent, cotTilt, sinPhi_sq, cosPhi_sq, sinBeamPol, cosBeamPol, sinTwoPhi] = trigTerms;
        auto const [realTerms, complexTerms] = sharedHelperTuple;
        auto const [x2, pulseLenSq, twoOverK, w02, beta0Sq, besselI0Value] = realTerms;
        auto const [Xm, rhoMod, Xm2, rhoModSq, besselJ0Value, besselJ1Value] = complexTerms;

        auto const envelopeAmp = defineTILTWAVEEnvelope(envelopeCoords, sharedHelperTuple);

        complex_pulse const result
            = (complex_pulse(0, -0.25) * math::exp(I * (carrierOmega * t - k * y * cosDouble)) * envelopeAmp
               * (besselJ1Value * sinDouble
                      * (sinBeamPol
                             * (x * (float_pulse(2.0) * Xm - I * (k * rhoModSq * sinDouble))
                                + cosDouble * (rhoModSq - float_pulse(2.0) * Xm2 - I * Xm * (k * rhoModSq * sinDouble)))
                         + cosBeamPol
                               * (x * (float_pulse(2.0) * Xm + I * (k * rhoModSq * sinDouble))
                                  + cosDouble * (-rhoModSq + float_pulse(2.0) * Xm2 + I * Xm * (k * rhoModSq * sinDouble))))
                  + k * rhoMod * besselJ0Value
                        * (Xm * (-x + Xm * cosDouble) * (sinBeamPol * sinPhi_sq)
                           - cosBeamPol * (x * sinPhi_sq * Xm + cosDouble * (float_pulse(-2.0) * rhoModSq + Xm2 * sinPhi_sq))))
               * twoOverK)
              / (speedCode * besselI0Value * rhoMod * rhoModSq);

        return phiSign * result.real() / sim.unit.speed();
    }

}
