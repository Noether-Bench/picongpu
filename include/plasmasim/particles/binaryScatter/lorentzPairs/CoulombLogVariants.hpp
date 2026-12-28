
#pragma once

#include "plasmasim/particles/binaryScatter/kernels_iface.hpp"
#include "plasmasim/particles/binaryScatter/lorentzPairs/LorentzPairScatter.hpp"
#include "plasmasim/particles/binaryScatter/lorentzPairs/CoulombLogVariants_iface.hpp"

#include <string>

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
                    template<typename T_LogParam>
                    struct ConstLogTerm
                    {
                        DEVICE_INLINE float_CLSN operator()(Variables const& v) const
                        {
                            return T_LogParam::logTerm;
                        }
                    };

                }

                template<typename T_Density>
                HOST_DEVICE_INLINE precision::float_CLSN densityToTwoThirds(T_Density const& localDensity)
                {
                    using namespace plasmasim::particles::binaryScatter::precision;
                    return math::pow(precisionConvert<float_CLSN>(localDensity), 2.0_COLL / 3.0_COLL);
                }

                template<typename T_LogParam, bool ifDiagnostic>
                struct LorentzPairScatterConstLogImpl
                {
                    template<typename T_ParticleFirst, typename T_Population1>
                    struct apply
                    {
                        using type = LorentzPairScatterConstLogImpl<T_LogParam, ifDiagnostic>;
                    };

                    static constexpr bool debugEnabled_m = ifDiagnostic;
                    HOST_INLINE LorentzPairScatterConstLogImpl(uint32_t currentStep) {};

                    using AccPairFunctorImpl = acc::LorentzPairScatter<acc::ConstLogTerm<T_LogParam>, ifDiagnostic>;
                    using AccPairFunctor = binaryScatter::acc::IPairwiseOp<AccPairFunctorImpl>;
                    using InterKernelType = CrossSpeciesCollision<false>;
                    using IntraKernelType = SameSpeciesCollision<false>;

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(
                        T_Executor const& worker,
                        NdVector<spatialDims> const& offset,
                        scalar_X const& localDensity0,
                        scalar_X const& localDensity1,
                        uint32_t const& candidateCount) const
                    {
                        return AccPairFunctor{AccPairFunctorImpl{acc::PairDensityTerms{
                            densityToTwoThirds(localDensity0),
                            densityToTwoThirds(localDensity1),
                            candidateCount}}};
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "LorentzPairScatterConstLog";
                    }
                };
            }
        }
    }

    namespace particles
    {
        namespace binaryScatter
        {
            namespace lorentzPairs
            {
                namespace acc
                {
                    struct DynamicLogTerm
                    {
                        DEVICE_INLINE float_CLSN operator()(Variables const& v) const
                        {
                            float_CLSN const minImpactRadius = minimumImpactRadius(v);

                            float_CLSN const logTerm = 0.5_COLL
                                                          * math::log(
                                                              1.0_COLL
                                                              + static_cast<float_CLSN>(screenDistanceSq_m)
                                                                    / (minImpactRadius * minImpactRadius));
                            return math::max(2._COLL, logTerm);
                        }

                        DEVICE_INLINE static float_CLSN classicalImpactRadius(Variables const& v)
                        {
                            float_CLSN const vacuumCoulombScale = 4._COLL * acclib::math::Pi<float_CLSN>::value
                                                                  * static_cast<float_CLSN>(
                                                                      sim.scaledUnits.getPermittivity()
                                                                      * sim.scaledUnits.getLightVelocity()
                                                                      * sim.scaledUnits.getLightVelocity());
                            float_CLSN const lightVelocitySq
                                = static_cast<float_CLSN>(sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity());

                            float_CLSN const impactFactor1 = math::abs((v.pairCharge0 * v.pairCharge1)) / vacuumCoulombScale;
                            float_CLSN const impactFactor2 = v.comLorentzGamma / v.summedMassGamma();
                            float_CLSN const impactFactor3
                                = (v.boostCoeff0 * v.boostCoeff1 / v.comMomentum0Norm2 * lightVelocitySq + 1._COLL);
                            return impactFactor1 * impactFactor2 * impactFactor3 / precision::WEIGHT_NORM_CLSN;
                        }

                        DEVICE_INLINE static float_CLSN minimumImpactRadius(Variables const& v)
                        {
                            float_CLSN const twoRadImpactRadius = classicalImpactRadius(v);
                            return math::max(
                                sim.scaledUnits.getReducedPlanck<float_CLSN>() * acclib::math::Pi<float_CLSN>::doubleValue
                                    / (2._COLL * math::sqrt(v.comMomentum0Norm2) / precision::WEIGHT_NORM_CLSN),
                                twoRadImpactRadius);
                        }

                        ACCLIB_ALIGN(screenDistanceSq_m, scalar_X);
                    };

                }

                template<bool ifDiagnostic>
                struct LorentzPairScatterDynamicLogImpl
                {
                    template<typename T_ParticleFirst, typename T_Population1>
                    struct apply
                    {
                        using type = LorentzPairScatterDynamicLogImpl<ifDiagnostic>;
                    };

                    using InterKernelType = CrossSpeciesCollision<true>;
                    using IntraKernelType = SameSpeciesCollision<true>;

                    static constexpr bool debugEnabled_m = ifDiagnostic;
                    HOST_INLINE LorentzPairScatterDynamicLogImpl(uint32_t currentStep) {};

                    using AccPairFunctorImpl = acc::LorentzPairScatter<acc::DynamicLogTerm, ifDiagnostic>;
                    using AccPairFunctor = binaryScatter::acc::IPairwiseOp<AccPairFunctorImpl>;

                    template<typename T_Executor>
                    HOST_DEVICE_INLINE auto operator()(
                        T_Executor const& worker,
                        NdVector<spatialDims> const& offset,
                        scalar_X const& localDensity0,
                        scalar_X const& localDensity1,
                        uint32_t const& candidateCount) const
                    {
                        return AccPairFunctor{AccPairFunctorImpl{acc::PairDensityTerms{
                            densityToTwoThirds(localDensity0),
                            densityToTwoThirds(localDensity1),
                            candidateCount}}};
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "LorentzPairScatterDynamicLog";
                    }
                };
            }
        }
    }
}
