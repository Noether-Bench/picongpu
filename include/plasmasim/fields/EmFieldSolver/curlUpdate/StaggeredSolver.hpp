
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlUpdateSolver.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/StaggeredSolver_iface.hpp"

#include <acclib/traits/GetPropertyTree.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_DeferTag>
            struct StepLimitChecker<Yee, T_DeferTag>
            {
                scalar_X operator()() const
                {
                    constexpr auto dt = getTimeIncrement();
                    constexpr auto cellPitchND = sim.scaledUnits.getCellExtent().shrink<spatialDims>();
                    constexpr scalar_X inverseSpacingSqSum
                        = (1.0 / (cellPitchND * cellPitchND)).componentSum();
                    ACCLIB_CASSERT_MSG(
                        step_limit_violation_check_your_simulation_param_file,
                        (sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity() * dt * dt * inverseSpacingSqSum)
                                <= 1.0
                            && sizeof(T_DeferTag*) != 0);

                    return 1.0_X / math::sqrt(inverseSpacingSqSum);
                }
            };

            template<>
            class FreqWavenumberRelation<Yee> : public FreqWavenumberRelationBase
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
                        auto const arg = 0.5 * kMag * direction[d] * step[d];
                        auto const term = math::sin(arg) / step[d];
                        rhs += term * term;
                    }
                    auto const freqOverC = math::sin(0.5 * angFreq * stepDuration) / (sim.scaledUnits.getLightVelocity() * stepDuration);
                    auto const lhs = freqOverC * freqOverC;
                    return rhs - lhs;
                }

                scalar_64 dispersionDerivative(scalar_64 const kMag) const
                {
                    auto result = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto const arg = 0.5 * kMag * direction[d] * step[d];
                        auto const term = math::sin(arg) / step[d];
                        auto const termSlope = 0.5 * direction[d] * math::cos(arg);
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
        template<>
        struct SolverLabelTraits<::plasmasim::fields::emSchemes::Yee>
        {
            static PropertyTree get()
            {
                auto propertyList = ::plasmasim::fields::emSchemes::Yee::describeProperties();
                propertyList["name"].value = "Yee";
                return propertyList;
            }
        };

    }
}
