
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/LowDispersionDifference.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/LowDispersionSolver_iface.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/traits/GetPropertyTree.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<uint32_t T_spurFreeDir, typename T_DeferTag>
            struct StepLimitChecker<SpurFree<T_spurFreeDir>, T_DeferTag>
            {
                scalar_X operator()() const
                {
                    constexpr scalar_X step[3]
                        = {sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), sim.scaledUnits.getCellExtent().z()};
                    constexpr auto spurFreeStep = step[T_spurFreeDir];

                    constexpr auto dt = getTimeIncrement();
                    ACCLIB_CASSERT_MSG(
                        step_limit_violation_check_your_simulation_param_file,
                        (sim.scaledUnits.getLightVelocity() * dt) <= spurFreeStep && sizeof(T_DeferTag*) != 0);

                    return spurFreeStep;
                }
            };

            template<uint32_t T_spurFreeDir>
            class FreqWavenumberRelation<SpurFree<T_spurFreeDir>> : public FreqWavenumberRelationBase
            {
            private:

                static constexpr uint32_t axis0 = T_spurFreeDir;
                static constexpr uint32_t axis1 = (axis0 + 1) % 3;
                static constexpr uint32_t axis2 = (axis0 + 2) % 3;


                vec3_64 const sizeSqVec = step * step;

                scalar_64 const courantInv = step[axis0] / static_cast<scalar_64>(sim.scaledUnits.getLightVelocity() * stepDuration);

                scalar_64 const boostCoefficient = courantInv
                                       * math::sin(
                                           acclib::math::Pi<scalar_64>::halfPi
                                           * static_cast<scalar_64>(sim.scaledUnits.getLightVelocity() * stepDuration) / step[axis0]);

                scalar_64 const delta = 0.25 * (1.0 - boostCoefficient * boostCoefficient);

                scalar_64 const cellRatio1 = axis1 < spatialDims ? step[axis0] / step[axis1] : 0.0;

                scalar_64 const cellRatio2 = axis2 < spatialDims ? step[axis0] / step[axis2] : 0.0;

                scalar_64 const neighborWeight0 = 0.125;

                scalar_64 const neighborWeight1 = 0.125 * cellRatio1 * cellRatio1;

                scalar_64 const neighborWeight2 = 0.125 * cellRatio2 * cellRatio2;

            public:
                FreqWavenumberRelation(scalar_64 const angFreq, vec3_64 const direction)
                    : FreqWavenumberRelationBase(angFreq, direction)
                {
                }

                scalar_64 relation(scalar_64 const kMag) const
                {
                    auto sinSqArr = sinSqPerAxis(kMag);
                    auto rhs = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                        rhs += sinSqArr[d] / sizeSqVec[d];
                    rhs -= 4.0 * delta * sinSqArr[axis0] * sinSqArr[axis0] / sizeSqVec[axis0];
                    rhs -= 4.0 * (neighborWeight1 / sizeSqVec[axis1] + neighborWeight0 / sizeSqVec[axis0]) * sinSqArr[axis0]
                           * sinSqArr[axis1];
                    rhs -= 4.0 * (neighborWeight2 / sizeSqVec[axis2] + neighborWeight0 / sizeSqVec[axis0]) * sinSqArr[axis0]
                           * sinSqArr[axis2];
                    auto const freqOverC = math::sin(0.5 * angFreq * stepDuration) / (sim.scaledUnits.getLightVelocity() * stepDuration);
                    auto const lhs = freqOverC * freqOverC;
                    return rhs - lhs;
                }

                scalar_64 dispersionDerivative(scalar_64 const kMag) const
                {
                    auto sinSqSlope = vec3_64::create(0.0);
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto const arg = 0.5 * kMag * direction[d] * step[d];
                        auto const s = math::sin(arg);
                        auto const sinSlope = 0.5 * direction[d] * step[d] * math::cos(arg);
                        sinSqSlope[d] = 2.0 * s * sinSlope;
                    }

                    auto sinSqArr = sinSqPerAxis(kMag);
                    auto result = 0.0;
                    for(uint32_t d = 0; d < spatialDims; d++)
                        result += sinSqSlope[d] / sizeSqVec[d];
                    result -= 4.0 * delta * sinSqArr[axis0] * sinSqSlope[axis0] / sizeSqVec[axis0];
                    result
                        -= 4.0 * (neighborWeight1 / sizeSqVec[axis1] + neighborWeight0 / sizeSqVec[axis0])
                           * (sinSqArr[axis0] * sinSqSlope[axis1] + sinSqSlope[axis0] * sinSqArr[axis1]);
                    result
                        -= 4.0 * (neighborWeight1 / sizeSqVec[axis1] + neighborWeight0 / sizeSqVec[axis0])
                           * (sinSqArr[axis0] * sinSqSlope[axis2] + sinSqSlope[axis0] * sinSqArr[axis2]);
                    return result;
                }

            private:
                vec3_64 sinSqPerAxis(scalar_64 const kMag) const
                {
                    auto result = vec3_64::create(0.0);
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto const arg = 0.5 * kMag * direction[d] * step[d];
                        auto const s = math::sin(arg);
                        result[d] = s * s;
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
        template<uint32_t T_spurFreeDir>
        struct SolverLabelTraits<::plasmasim::fields::emSchemes::SpurFree<T_spurFreeDir>>
        {
            static PropertyTree get()
            {
                auto propertyList = ::plasmasim::fields::emSchemes::SpurFree<T_spurFreeDir>::describeProperties();
                propertyList["name"].value = "SpurFree";
                return propertyList;
            }
        };

    }
}
