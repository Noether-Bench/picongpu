
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"

#include <acclib/math/Vector.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            class FreqWavenumberRelationBase
            {
            public:
                FreqWavenumberRelationBase(scalar_64 const angFreq, vec3_64 const direction)
                    : angFreq(angFreq)
                    , direction(direction)
                {
                }

            protected:
                scalar_64 const stepDuration = static_cast<scalar_64>(getTimeIncrement());

                vec3_64 const step = precisionConvert<scalar_64>(sim.scaledUnits.getCellExtent());

                scalar_64 const angFreq;

                vec3_64 const direction;
            };

            template<typename T_FieldScheme>
            class FreqWavenumberRelation : public FreqWavenumberRelationBase
            {
            public:
                FreqWavenumberRelation(scalar_64 const angFreq, vec3_64 const direction)
                    : FreqWavenumberRelationBase(angFreq, direction)
                {
                }

                scalar_64 relation(scalar_64 const kMag) const
                {
                    auto rhs = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto const term = kMag * direction[d];
                        rhs += term * term;
                    }
                    auto const freqOverC = angFreq / sim.scaledUnits.getLightVelocity();
                    auto const lhs = freqOverC * freqOverC;
                    return rhs - lhs;
                }

                scalar_64 dispersionDerivative(scalar_64 const kMag) const
                {
                    auto result = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto const term = kMag * direction[d];
                        auto const termSlope = direction[d];
                        result += 2.0 * term * termSlope;
                    }
                    return result;
                }
            };

        }
    }
}
