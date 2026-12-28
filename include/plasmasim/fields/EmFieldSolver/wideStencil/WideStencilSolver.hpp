
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/wideStencil/WideStencilSolver_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/wideStencil/WideDifference.hpp"
#include "plasmasim/fields/EmFieldSolver/wideStencil/StencilWeights.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/differenceOps/CrossDifference.hpp"

#include <acclib/traits/GetPropertyTree.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<uint32_t T_stencilWidth>
            struct StepLimitChecker<HighOrderFDTD<T_stencilWidth>>
            {
                scalar_X operator()() const
                {
                    auto weights = highOrder::StencilCoefficients<T_stencilWidth>{};
                    auto alternatingSum = 0.0_X;
                    for(uint32_t i = 0u; i < T_stencilWidth; i++)
                    {
                        auto const term = (i % 2) ? -weights[i] : weights[i];
                        alternatingSum += term;
                    }
                    constexpr auto cellPitchND = sim.scaledUnits.getCellExtent().shrink<spatialDims>();
                    constexpr scalar_X inverseSpacingSqSum
                        = (1.0 / (cellPitchND * cellPitchND)).componentSum();
                    auto const correctedInvSqSum = inverseSpacingSqSum * alternatingSum * alternatingSum;
                    auto const cflLimit = 1.0_X / math::sqrt(correctedInvSqSum);
                    constexpr auto dt = getTimeIncrement();
                    if(sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity() * dt * dt * correctedInvSqSum > 1.0_X)
                    {
                        throw std::runtime_error(
                            std::string(
                                "Courant-Friedrichs-Lewy condition check failed, check your simulation_param.hpp file\n")
                            + "Courant Friedrichs Lewy condition: c * dt <= " + std::to_string(cflLimit)
                            + " ? (c * dt = " + std::to_string(sim.scaledUnits.getLightVelocity() * dt) + ")");
                    }

                    return cflLimit;
                }
            };

            template<uint32_t T_stencilWidth>
            class FreqWavenumberRelation<HighOrderFDTD<T_stencilWidth>> : public FreqWavenumberRelationBase
            {
            public:
                FreqWavenumberRelation(scalar_64 const angFreq, vec3_64 const direction)
                    : FreqWavenumberRelationBase(angFreq, direction)
                {
                }

                scalar_64 relation(scalar_64 const kMag) const
                {
                    auto weights = highOrder::StencilCoefficients<T_stencilWidth>{};
                    auto rhs = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto term = 0.0;
                        for(uint32_t l = 0; l < T_stencilWidth; l++)
                        {
                            auto const arg = (static_cast<scalar_64>(l) + 0.5) * kMag * direction[d] * step[d];
                            term += weights[l] * math::sin(arg) / step[d];
                        }
                        rhs += term * term;
                    }
                    auto const freqOverC = math::sin(0.5 * angFreq * stepDuration) / (sim.scaledUnits.getLightVelocity() * stepDuration);
                    auto const lhs = freqOverC * freqOverC;
                    return rhs - lhs;
                }

                scalar_64 dispersionDerivative(scalar_64 const kMag) const
                {
                    auto weights = highOrder::StencilCoefficients<T_stencilWidth>{};
                    auto result = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto term = 0.0;
                        auto termSlope = 0.0;
                        for(uint32_t l = 0; l < T_stencilWidth; l++)
                        {
                            auto const arg = (static_cast<scalar_64>(l) + 0.5) * kMag * direction[d] * step[d];
                            term += weights[l] * math::sin(arg) / step[d];
                            termSlope
                                += weights[l] * (static_cast<scalar_64>(l) + 0.5) * direction[d] * math::cos(arg);
                        }
                        result += 2.0 * term * termSlope;
                    }
                    return result;
                }
            };
        }
    }
}

namespace acclib
{
    namespace traits
    {
        template<uint32_t T_stencilWidth>
        struct SolverLabelTraits<::plasmasim::fields::emSchemes::HighOrderFDTD<T_stencilWidth>>
        {
            static PropertyTree get()
            {
                acclib::traits::PropertyTree propertyList("name", "other");
                propertyList["param"] = std::string("Arbitrary order CURLSTEP, order ") + std::to_string(T_stencilWidth);

                return propertyList;
            }
        };

    }
}
