

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/background/templates/tightTiltPulse/TiltPulseTight.hpp"

#include <acclib/math/Complex.hpp>
#include <acclib/types.hpp>

namespace plasmasim::templates::tightTiltPulse
{
    using TiltWaveElectricField = TiltPulseTight<ElectricField>;

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveElectricField::calcTILTWAVEFieldX(vec3_64 const& pos, scalar_64 const time) const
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
            = (complex_pulse(0, 0.25) * math::exp(I * (carrierOmega * t - k * y * cosDouble)) * envelopeAmp
               * (k * rhoMod * besselJ0Value
                      * ((rhoModSq - x2 + x * Xm * cosDouble) * (sinBeamPol * sinPhi_sq)
                         + cosBeamPol * (rhoModSq + rhoModSq * cosPhi_sq - x2 * sinPhi_sq - x * cosDouble * sinPhi_sq * Xm))
                  + besselJ1Value * sinDouble
                        * (+sinBeamPol
                               * (-rhoModSq + float_pulse(2.0) * x2 - I * rhoModSq * Xm * (k * sinDouble)
                                  + x * cosDouble * (float_pulse(-2.0) * Xm - I * rhoModSq * (k * sinDouble)))
                           + cosBeamPol
                                 * (-rhoModSq + float_pulse(2.0) * x2 + I * rhoModSq * Xm * (k * sinDouble)
                                    + x * cosDouble * (float_pulse(+2.0) * Xm + I * rhoModSq * (k * sinDouble)))))
               * twoOverK)
              / (rhoMod * rhoModSq * besselI0Value);

        return phiSign * result.real();
    }

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveElectricField::calcTILTWAVEFieldY(vec3_64 const& pos, scalar_64 const time) const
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
                                  * (besselJ1Value
                                         * (cosBeamPol * (Xm - float_pulse(2.0) * x * cosDouble - Xm * cosPhi_sq)
                                            + (float_pulse(1.0) + cosPhi_sq) * sinBeamPol * Xm)
                                     + I * rhoMod * besselJ0Value * ((cosBeamPol - sinBeamPol) * sinPhi_sq))
                                  * twoOverK)
                                 / (float_pulse(4.0) * besselI0Value * rhoMod);

        return result.real();
    }

    template<>
    HOST_DEVICE_INLINE float_pulse TiltWaveElectricField::calcTILTWAVEFieldZ(vec3_64 const& pos, scalar_64 const time) const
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
            = (complex_pulse(0, 0.125) * math::exp(I * (carrierOmega * t - k * y * cosDouble)) * envelopeAmp
               * (float_pulse(2.0) * k * rhoMod * besselJ0Value
                      * (x * (cosBeamPol + sinBeamPol) * sinPhi_sq * Xm
                         + cosDouble
                               * (cosBeamPol * sinPhi_sq * Xm2
                                  + sinBeamPol * (float_pulse(2.0) * rhoModSq - Xm2 * sinPhi_sq)))
                  + besselJ1Value * sinDouble
                        * (cosBeamPol
                               * (float_pulse(-4.0) * x * Xm + float_pulse(2.0) * cosDouble * (rhoModSq - float_pulse(2.0) * Xm2)
                                  + complex_pulse(0, 2) * rhoModSq * (x - Xm * cosDouble) * (k * sinDouble))
                           + sinBeamPol
                                 * (float_pulse(-4.0) * x * Xm - float_pulse(2.0) * cosDouble * (rhoModSq - float_pulse(2.0) * Xm2)
                                    - complex_pulse(0, 2) * rhoModSq * (k * x * sinDouble) + I * rhoModSq * Xm * (k * sinTwoPhi))))
               * twoOverK)
              / (besselI0Value * rhoMod * rhoModSq);

        return phiSign * result.real();
    }

}
