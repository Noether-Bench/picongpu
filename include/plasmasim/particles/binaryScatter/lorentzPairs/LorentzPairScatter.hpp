
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/param.hpp"

#include <acclib/random/distributions/Uniform.hpp>

#include <cmath>
#include <cstdio>
#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace lorentzPairs
            {
                namespace acc
                {
                    using namespace acclib;
                    using namespace plasmasim::particles::binaryScatter::precision;
                    constexpr float_CLSN c = static_cast<float_CLSN>(sim.scaledUnits.getLightVelocity());

                    struct ScatterAngles
                    {
                        float_CLSN polarCos;
                        float_CLSN polarSin;
                        float_CLSN azimuthCos;
                        float_CLSN azimuthSin;
                    };

                    DEVICE_INLINE vec3_CLSN scatterAlongZ(float_CLSN const momentumNorm, ScatterAngles const& angles)
                    {
                        vec3_CLSN scatterVec;
                        scatterVec[0] = momentumNorm * angles.polarSin * angles.azimuthCos;
                        scatterVec[1] = momentumNorm * angles.polarSin * angles.azimuthSin;
                        scatterVec[2] = momentumNorm * angles.polarCos;
                        return scatterVec;
                    }

                    DEVICE_INLINE vec3_CLSN scatterAroundMomentum(
                        vec3_CLSN const& p,
                        float_CLSN const momentumNorm,
                        float_CLSN const momentumPerp,
                        ScatterAngles const& angles)
                    {
                        vec3_CLSN scatterVec;
                        scatterVec[0] = (p.x() * p.z() * angles.polarSin * angles.azimuthCos
                                         - p.y() * momentumNorm * angles.polarSin * angles.azimuthSin)
                                            / momentumPerp
                                        + p.x() * angles.polarCos;
                        scatterVec[1] = (p.y() * p.z() * angles.polarSin * angles.azimuthCos
                                         + p.x() * momentumNorm * angles.polarSin * angles.azimuthSin)
                                            / momentumPerp
                                        + p.y() * angles.polarCos;
                        scatterVec[2] = -1.0_COLL * momentumPerp * angles.polarSin * angles.azimuthCos + p.z() * angles.polarCos;
                        return scatterVec;
                    }

                    DEVICE_INLINE vec3_CLSN
                    scatterComMomentum(vec3_CLSN const p, float_CLSN const cosScatter, float_CLSN const phi)
                    {
                        ScatterAngles angles;
                        angles.polarCos = cosScatter;
                        acclib::math::sincos(phi, angles.azimuthSin, angles.azimuthCos);
                        angles.polarSin = math::sqrt(1.0_COLL - cosScatter * cosScatter);

                        float_CLSN const momentumNorm = math::sqrt(acclib::math::euclideanNormSq(p));
                        float_CLSN const momentumPerp = math::sqrt(p.x() * p.x() + p.y() * p.y());
                        if(momentumPerp <= math::max(std::numeric_limits<float_CLSN>::epsilon(), 1.0e-10_COLL) * momentumNorm)
                            return scatterAlongZ(momentumNorm, angles);
                        return scatterAroundMomentum(p, momentumNorm, momentumPerp, angles);
                    }

                    DEVICE_INLINE float_CLSN scatterAnisotropy(float_CLSN const s12)
                    {
                        float_CLSN const s2 = s12 * s12;
                        return 0.37_COLL * s12 - 0.005_COLL * s2 - 0.0064_COLL * s2 * s12;
                    }

                    DEVICE_INLINE float_CLSN sampleCosScatter(float_CLSN const s12, float_CLSN const u)
                    {
                        if(s12 < 4._COLL)
                        {
                            float_CLSN const alpha = scatterAnisotropy(s12);
                            float_CLSN const sinSqHalf = alpha * u / math::sqrt((1._COLL - u) + alpha * alpha * u);
                            return 1._COLL - 2.0_COLL * sinSqHalf;
                        }
                        else
                            return 2._COLL * u - 1._COLL;
                    }

                    struct ComFrameBoost
                    {
                        float_CLSN comLorentzGamma;
                        float_CLSN lorentzFactorA;
                        vec3_CLSN comVelocity;
                    };

                    DEVICE_INLINE float_CLSN velocityAlongBoost(
                        ComFrameBoost const& boost,
                        vec3_CLSN const& inMomentum,
                        float_CLSN const mass,
                        float_CLSN const gamma)
                    {
                        vec3_CLSN inVelocity = inMomentum / gamma / mass;
                        return acclib::math::dot(boost.comVelocity, inVelocity);
                    }

                    DEVICE_INLINE float_CLSN boostCoefficient(
                        ComFrameBoost const& boost,
                        vec3_CLSN inMomentum,
                        float_CLSN mass,
                        float_CLSN gamma)
                    {
                        float_CLSN const dot = velocityAlongBoost(boost, inMomentum, mass, gamma);
                        float_CLSN val = boost.comLorentzGamma * gamma - dot * (boost.comLorentzGamma * gamma / (c * c));
                        val *= mass;
                        return val;
                    }

                    DEVICE_INLINE vec3_CLSN toComFrame(
                        ComFrameBoost const& boost,
                        vec3_CLSN inMomentum,
                        float_CLSN mass,
                        float_CLSN gamma)
                    {
                        float_CLSN const dot = velocityAlongBoost(boost, inMomentum, mass, gamma);
                        float_CLSN factor = (boost.lorentzFactorA * dot - boost.comLorentzGamma);
                        factor *= mass * gamma;
                        vec3_CLSN diff = factor * boost.comVelocity;
                        return inMomentum + diff;
                    }

                    DEVICE_INLINE vec3_CLSN comToLab(
                        ComFrameBoost const& boost,
                        vec3_CLSN comMomentum,
                        float_CLSN mass,
                        float_CLSN boostCoefficient)
                    {
                        float_CLSN dot = acclib::math::dot(boost.comVelocity, comMomentum);
                        float_CLSN factor = (boost.lorentzFactorA * dot + boostCoefficient * boost.comLorentzGamma);
                        vec3_CLSN diff = factor * boost.comVelocity;

                        return comMomentum + diff;
                    }

                    struct Variables
                    {
                        ACCLIB_ALIGN(weightFrac0, float_CLSN);
                        ACCLIB_ALIGN(weightFrac1, float_CLSN);
                        ACCLIB_ALIGN(inMomentum0, vec3_CLSN);
                        ACCLIB_ALIGN(inMomentum1, vec3_CLSN);
                        ACCLIB_ALIGN(restMass, float_CLSN);
                        ACCLIB_ALIGN(particleMass1, float_CLSN);
                        ACCLIB_ALIGN(pairCharge0, float_CLSN);
                        ACCLIB_ALIGN(pairCharge1, float_CLSN);
                        ACCLIB_ALIGN(lorentzGamma0, float_CLSN);
                        ACCLIB_ALIGN(lorentzGamma1, float_CLSN);
                        ACCLIB_ALIGN(comVelocity, vec3_CLSN);

                        ACCLIB_ALIGN(comMomentum0, vec3_CLSN);
                        ACCLIB_ALIGN(comMomentum0Norm2, float_CLSN);
                        ACCLIB_ALIGN(comLorentzGamma, float_CLSN);
                        ACCLIB_ALIGN(lorentzFactorA, float_CLSN);
                        ACCLIB_ALIGN(boostCoeff0, float_CLSN);
                        ACCLIB_ALIGN(boostCoeff1, float_CLSN);

                        DEVICE_INLINE float_CLSN summedMassGamma() const
                        {
                            return restMass * lorentzGamma0 + particleMass1 * lorentzGamma1;
                        }

                        template<typename T_Ptcl0, typename T_Ptcl1>
                        DEVICE_INLINE Variables(T_Ptcl0 const& ptcl0, T_Ptcl1 const& ptcl1)
                            : weightFrac0(precisionConvert<float_CLSN>(ptcl0[weighting_]) / WEIGHT_NORM_CLSN)
                            , weightFrac1(precisionConvert<float_CLSN>(ptcl1[weighting_]) / WEIGHT_NORM_CLSN)
                            , inMomentum0(precisionConvert<float_CLSN>(ptcl0[momentum_]) / weightFrac0)
                            , inMomentum1(precisionConvert<float_CLSN>(ptcl1[momentum_]) / weightFrac1)
                            , restMass(
                                  precisionConvert<float_CLSN>(
                                      plasmasim::traits::attribute::particleMassOf(WEIGHT_NORM_CLSN, ptcl0)))
                            , particleMass1(
                                  precisionConvert<float_CLSN>(
                                      plasmasim::traits::attribute::particleMassOf(WEIGHT_NORM_CLSN, ptcl1)))
                            , pairCharge0(
                                  precisionConvert<float_CLSN>(
                                      plasmasim::traits::attribute::weightedCharge(WEIGHT_NORM_CLSN, ptcl0)))
                            , pairCharge1(
                                  precisionConvert<float_CLSN>(
                                      plasmasim::traits::attribute::weightedCharge(WEIGHT_NORM_CLSN, ptcl1)))
                            , lorentzGamma0(plasmasim::gamma<float_CLSN>(inMomentum0, restMass))
                            , lorentzGamma1(plasmasim::gamma<float_CLSN>(inMomentum1, particleMass1))
                            , comVelocity((inMomentum0 + inMomentum1) / summedMassGamma())
                        {
                            float_CLSN const comVelocityNorm2 = acclib::math::euclideanNormSq(comVelocity);

                            if(comVelocityNorm2 != 0.0_COLL)
                                boostToMovingFrame(comVelocityNorm2);
                            else
                                keepRestFrame();
                            comMomentum0Norm2 = acclib::math::euclideanNormSq(comMomentum0);
                        }

                    private:
                        DEVICE_INLINE void boostToMovingFrame(float_CLSN const comVelocityNorm2)
                        {
                            float_CLSN const comVelocityAbs = math::sqrt(comVelocityNorm2);
                            float_CLSN const comBeta = comVelocityAbs / c;
                            comLorentzGamma = 1.0_COLL / math::sqrt((1.0_COLL - comBeta) * (1.0_COLL + comBeta));
                            lorentzFactorA = (comLorentzGamma - 1.0_COLL) / comVelocityNorm2;

                            ComFrameBoost const boost{comLorentzGamma, lorentzFactorA, comVelocity};
                            boostCoeff0 = boostCoefficient(boost, inMomentum0, restMass, lorentzGamma0);
                            boostCoeff1 = boostCoefficient(boost, inMomentum1, particleMass1, lorentzGamma1);
                            comMomentum0 = toComFrame(boost, inMomentum0, restMass, lorentzGamma0);
                        }

                        DEVICE_INLINE void keepRestFrame()
                        {
                            comLorentzGamma = 1.0_COLL;
                            lorentzFactorA = 1.0_COLL / (2.0_COLL * c * c);
                            boostCoeff0 = restMass * lorentzGamma0;
                            boostCoeff1 = particleMass1 * lorentzGamma1;
                            comMomentum0 = inMomentum0;
                        }
                    };

                    DEVICE_INLINE float_CLSN computeRelativeComVelocity(Variables const& v)
                    {
                        float_CLSN const comMomentumMag0 = math::sqrt(v.comMomentum0Norm2);
                        float_CLSN val = v.summedMassGamma() * comMomentumMag0;
                        val = val / (v.boostCoeff0 * v.boostCoeff1 * v.comLorentzGamma);
                        return val;
                    }

                    template<bool ifDiagnostic>
                    struct LorentzPairScatterBase
                    {
                        DEVICE_INLINE void accumulateDebug(
                            float_CLSN const& sumLogTerm_p,
                            float_CLSN const& sumPathLength_p)
                        {
                        }
                    };

                    template<>
                    struct LorentzPairScatterBase<true>
                    {
                        ACCLIB_ALIGN(accumCoulombLog = 0._COLL, float_CLSN);
                        ACCLIB_ALIGN(accumScreenParam = 0._COLL, float_CLSN);
                        ACCLIB_ALIGN(useCount = 0u, uint32_t);

                        DEVICE_INLINE void accumulateDebug(
                            float_CLSN const& sumLogTerm_p,
                            float_CLSN const& sumPathLength_p)
                        {
                            accumCoulombLog += sumLogTerm_p;
                            accumScreenParam += sumPathLength_p;
                            useCount++;
                        }
                    };

                    struct PairDensityTerms
                    {
                        float_CLSN densityPow0;
                        float_CLSN densityPow1;
                        uint32_t candidatePartners;
                    };

                    template<typename T_LogTermFunctor, bool ifDiagnostic>
                    struct LorentzPairScatter : public LorentzPairScatterBase<ifDiagnostic>
                    {
                        HOST_DEVICE_INLINE LorentzPairScatter(PairDensityTerms const& terms)
                            : densityPow0(terms.densityPow0)
                            , densityPow1(terms.densityPow1)
                            , repeatFactor(1u)
                            , candidateCount(terms.candidatePartners) {};

                        ACCLIB_ALIGN(logEvaluator, T_LogTermFunctor);
                        ACCLIB_ALIGN(densityPow0, float_CLSN);
                        ACCLIB_ALIGN(densityPow1, float_CLSN);
                        ACCLIB_ALIGN(repeatFactor, float_CLSN);
                        ACCLIB_ALIGN(candidateCount, uint32_t);

                    private:
                        DEVICE_INLINE float_CLSN pairDensityFactor(Variables const& v) const
                        {
                            return candidateCount * math::max(v.weightFrac0, v.weightFrac1)
                                   * WEIGHT_NORM_CLSN / static_cast<float_CLSN>(repeatFactor)
                                   / CELL_VOLUME_CLSN;
                        }

                        DEVICE_INLINE float_CLSN nominalPathLength(
                            Variables const& v,
                            float_CLSN const& logTerm,
                            float_CLSN const pairRateScale) const
                        {
                            float_CLSN pathFactor0
                                = (DELTA_T_CLSN * logTerm * v.pairCharge0 * v.pairCharge0 * v.pairCharge1 * v.pairCharge1)
                                  / (4.0_COLL * acclib::math::Pi<float_CLSN>::value * PERMITTIVITY_CLSN * PERMITTIVITY_CLSN * c * c * c
                                     * c * v.restMass * v.lorentzGamma0 * v.particleMass1 * v.lorentzGamma1);
                            pathFactor0 *= 1.0_COLL / WEIGHT_NORM_CLSN / WEIGHT_NORM_CLSN;
                            float_CLSN const pathFactor1 = v.comLorentzGamma * math::sqrt(v.comMomentum0Norm2)
                                                          / v.summedMassGamma();
                            float_CLSN const pathFactor2
                                = v.boostCoeff0 * v.boostCoeff1 * c * c / v.comMomentum0Norm2 + 1.0_COLL;
                            return pathFactor0 * pathFactor1 * pathFactor2 * pathFactor2 * pairRateScale;
                        }

                        DEVICE_INLINE float_CLSN maxPathLength(Variables const& v, float_CLSN const pairRateScale) const
                        {
                            float_CLSN relativeComVelocity = computeRelativeComVelocity(v);
                            float_CLSN pathMax = math::pow(
                                                    4.0_COLL * acclib::math::Pi<float_CLSN>::value / 3._COLL,
                                                    1.0_COLL / 3.0_COLL)
                                                * DELTA_T_CLSN * (v.restMass + v.particleMass1)
                                                / math::max(v.restMass * densityPow0, v.particleMass1 * densityPow1)
                                                * relativeComVelocity;
                            pathMax *= pairRateScale;
                            return pathMax;
                        }

                        DEVICE_INLINE float_CLSN scatterPathLength(Variables const& v, float_CLSN const& logTerm) const
                        {
                            float_CLSN const pairRateScale = pairDensityFactor(v);
                            float_CLSN const pathNominal = nominalPathLength(v, logTerm, pairRateScale);
                            float_CLSN const pathMax = maxPathLength(v, pairRateScale);
                            return math::min(pathNominal, pathMax);
                        }

                        DEVICE_INLINE float_CLSN evaluatePathLength(Variables const& v)
                        {
                            float_CLSN const logTerm = logEvaluator(v);
                            float_CLSN const s12 = scatterPathLength(v, logTerm);
                            LorentzPairScatterBase<ifDiagnostic>::accumulateDebug(logTerm, s12);
                            return s12;
                        }

                        template<typename T_Executor, typename T_Sampler>
                        DEVICE_INLINE vec3_CLSN sampleScatteredComMomentum(
                            Variables const& v,
                            T_Executor const& worker,
                            T_Sampler& rng,
                            float_CLSN const& s12) const
                        {
                            float_CLSN unitIntervalSample = rng(worker);

                            float_CLSN const cosScatter = sampleCosScatter(s12, unitIntervalSample);
                            float_CLSN const phi = 2.0_COLL * PI * rng(worker);
                            return scatterComMomentum(v.comMomentum0, cosScatter, phi);
                        }

                        template<typename T_Executor, typename T_Sampler, typename T_Ptcl0, typename T_Ptcl1>
                        DEVICE_INLINE void writeLabMomenta(
                            Variables const& v,
                            T_Executor const& worker,
                            T_Sampler& rng,
                            vec3_CLSN const& scatteredCom0,
                            T_Ptcl0& ptcl0,
                            T_Ptcl1& ptcl1) const
                        {
                            ComFrameBoost const boost{v.comLorentzGamma, v.lorentzFactorA, v.comVelocity};
                            auto const updateMomentum = [&](auto& ptcl,
                                                            vec3_CLSN const& comMomentum,
                                                            float_CLSN const mass,
                                                            float_CLSN const boostCoeff,
                                                            float_CLSN const weightFrac)
                            {
                                vec3_CLSN const outMomentum = comToLab(boost, comMomentum, mass, boostCoeff);
                                ptcl[momentum_] = precisionConvert<scalar_X>(outMomentum * weightFrac);
                            };

                            if(v.weightFrac0 > v.weightFrac1)
                            {
                                updateMomentum(ptcl1, -1.0_COLL * scatteredCom0, v.particleMass1, v.boostCoeff1, v.weightFrac1);
                                if((v.weightFrac1 / v.weightFrac0) - rng(worker) > 0.0_COLL)
                                    updateMomentum(ptcl0, scatteredCom0, v.restMass, v.boostCoeff0, v.weightFrac0);
                            }
                            else
                            {
                                updateMomentum(ptcl0, scatteredCom0, v.restMass, v.boostCoeff0, v.weightFrac0);
                                if((v.weightFrac0 / v.weightFrac1) - rng(worker) >= 0.0_COLL)
                                    updateMomentum(ptcl1, -1.0_COLL * scatteredCom0, v.particleMass1, v.boostCoeff1, v.weightFrac1);
                            }
                        }

                        template<typename T_LaneContext, typename T_Ptcl0, typename T_Ptcl1>
                        DEVICE_INLINE void applyScatter(
                            Variables const& v,
                            T_LaneContext const& ctx,
                            T_Ptcl0& ptcl0,
                            T_Ptcl1& ptcl1,
                            float_CLSN const& s12) const
                        {
                            auto const& worker = *ctx.m_workerPtr;
                            auto& randomHandle = *ctx.m_hRandom;
                            using UniformRealDistribution = acclib::random::distributions::Uniform<
                                acclib::random::distributions::uniform::ExcludeUpperBound<float_CLSN>::Reduced>;
                            auto rng = randomHandle.template bindSampler<UniformRealDistribution>();
                            vec3_CLSN const scatteredCom0 = sampleScatteredComMomentum(v, worker, rng, s12);
                            writeLabMomenta(v, worker, rng, scatteredCom0, ptcl0, ptcl1);
                        }

                    public:
                        template<typename T_LaneContext, typename T_Ptcl0, typename T_Ptcl1>
                        DEVICE_INLINE void operator()(T_LaneContext const& ctx, T_Ptcl0& ptcl0, T_Ptcl1& ptcl1)
                        {
                            auto const atRest = [](auto const& ptcl) { return ptcl[momentum_] == vec3_X{0.0_X, 0.0_X, 0.0_X}; };
                            if(atRest(ptcl0) && atRest(ptcl1))
                                return;
                            Variables const v{ptcl0, ptcl1};
                            if(v.comMomentum0Norm2 == 0.0_COLL)
                                return;
                            applyScatter(v, ctx, ptcl0, ptcl1, evaluatePathLength(v));
                        }
                    };
                }
            }
        }
    }
}
