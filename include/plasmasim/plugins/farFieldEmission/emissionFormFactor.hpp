
#pragma once


#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/utilities.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            struct CoherentFormFactorConcept
            {
                HOST_DEVICE_INLINE CoherentFormFactorConcept(scalar_X const angFreq, vector_double const& viewUnitVec);

                HOST_DEVICE_INLINE scalar_X operator()(scalar_X const N) const;
            };

            namespace detail
            {
                HOST_DEVICE_INLINE auto halfCellPhase(scalar_X const angFreq, vector_double const& viewUnitVec, uint32_t const d)
                {
                    return viewUnitVec[d] * sim.scaledUnits.getCellExtent()[d] / (sim.scaledUnits.getLightVelocity() * 2.0_X)
                           * angFreq;
                }

                struct CoherenceWeighting
                {
                    HOST_DEVICE_INLINE explicit CoherenceWeighting(scalar_X const factor) : coherenceFactor(factor)
                    {
                    }

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const N) const
                    {
                        return math::sqrt(N + (N * N - N) * coherenceFactor);
                    }

                private:
                    scalar_X const coherenceFactor;
                };
            }

            namespace coherentFormFactor_shape3D
            {
                template<uint32_t T_interpDegree>
                struct CoherentFormFactor : public detail::CoherenceWeighting
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const angFreq, vector_double const& viewUnitVec)
                        : detail::CoherenceWeighting(computeCoherenceFactor(angFreq, viewUnitVec))
                    {
                    }

                private:
                    HOST_DEVICE_INLINE static scalar_X
                    computeCoherenceFactor(scalar_X const angFreq, vector_double const& viewUnitVec)
                    {
                        scalar_X sincProduct = 1.0_X;
                        for(uint32_t d = 0; d < AXES3; ++d)
                            sincProduct *= acclib::math::sinOverArg(detail::halfCellPhase(angFreq, viewUnitVec, d));
                        return acclib::math::constPow(sincProduct, static_cast<uint32_t>(2u) * T_interpDegree);
                    }
                };
            }

            namespace emissionFormFactor_CIC_3D
            {
                using CoherentFormFactor = coherentFormFactor_shape3D::CoherentFormFactor<1>;
            }

            namespace emissionFormFactor_TSC_3D
            {
                using CoherentFormFactor = coherentFormFactor_shape3D::CoherentFormFactor<2>;
            }

            namespace emissionFormFactor_PCS_3D
            {
                using CoherentFormFactor = coherentFormFactor_shape3D::CoherentFormFactor<3>;
            }

            namespace emissionFormFactor_CIC_1Dy
            {
                struct CoherentFormFactor : public detail::CoherenceWeighting
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const angFreq, vector_double const&)
                        : detail::CoherenceWeighting(
                              ionMath::square(
                                  acclib::math::sinOverArg(
                                      sim.scaledUnits.getCellExtent().y() / (sim.scaledUnits.getLightVelocity() * 2.0_X) * angFreq)))
                    {
                    }
                };
            }

            namespace emissionFormFactor_Gauss_spherical
            {
                struct CoherentFormFactor : public detail::CoherenceWeighting
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const angFreq, vector_double const&)
                        : detail::CoherenceWeighting(
                              ionMath::square(math::exp(-0.5_X * ionMath::square(angFreq * 0.5_X * sim.scaledUnits.getStepSize()))))
                    {
                    }
                };
            }

            namespace emissionFormFactor_Gauss_cell
            {
                struct CoherentFormFactor : public detail::CoherenceWeighting
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const angFreq, vector_double const& viewUnitVec)
                        : detail::CoherenceWeighting(computeCoherenceFactor(angFreq, viewUnitVec))
                    {
                    }

                private:
                    HOST_DEVICE_INLINE static scalar_X
                    computeCoherenceFactor(scalar_X const angFreq, vector_double const& viewUnitVec)
                    {
                        auto phaseSquareSum = ionMath::square(detail::halfCellPhase(angFreq, viewUnitVec, 0u));
                        for(uint32_t d = 1u; d < AXES3; ++d)
                            phaseSquareSum += ionMath::square(detail::halfCellPhase(angFreq, viewUnitVec, d));
                        return ionMath::square(math::exp(-0.5_X * phaseSquareSum));
                    }
                };
            }

            namespace emissionFormFactor_incoherent
            {
                struct CoherentFormFactor
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const, vector_double const&)
                    {
                    }

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const N) const
                    {
                        return math::sqrt(N);
                    }
                };
            }

            namespace emissionFormFactor_coherent
            {
                struct CoherentFormFactor
                {
                    HOST_DEVICE_INLINE CoherentFormFactor(scalar_X const, vector_double const&)
                    {
                    }

                    HOST_DEVICE_INLINE scalar_X operator()(scalar_X const N) const
                    {
                        return N;
                    }
                };
            }

        }
    }
}
