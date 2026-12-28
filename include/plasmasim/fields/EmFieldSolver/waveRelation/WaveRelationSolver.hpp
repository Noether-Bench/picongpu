
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_FieldScheme>
            struct FreqWavenumberRelationSolver
            {
                scalar_64 operator()(scalar_64 angFreq, vec3_64 direction) const
                {
                    auto freqRelation = FreqWavenumberRelation<T_FieldScheme>{angFreq, direction};
                    auto kEstimate = angFreq * sim.scaledUnits.getLightVelocity();
                    auto const solverStepLimit = 100;
                    for(uint32_t d = 0; d < solverStepLimit; d++)
                    {
                        auto const derivative = freqRelation.dispersionDerivative(kEstimate);
                        constexpr auto slopeTolerance = 1e-5;
                        if(math::abs(derivative) < slopeTolerance)
                            break;
                        kEstimate = kEstimate - freqRelation.relation(kEstimate) / derivative;
                    }
                    return kEstimate;
                }
            };

        }
    }
}
