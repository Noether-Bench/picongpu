
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/CorrectedSolver_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/dispersionCorrected/CorrectedDifference.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelation.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlUpdateSolver.hpp"

#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/traits/GetPropertyTree.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            template<typename T_DeferTag>
            struct StepLimitChecker<CKC, T_DeferTag>
            {
                scalar_X operator()() const
                {
                    constexpr scalar_X step[3]
                        = {sim.scaledUnits.getCellExtent().x(), sim.scaledUnits.getCellExtent().y(), sim.scaledUnits.getCellExtent().z()};
                    constexpr scalar_X cdt = sim.scaledUnits.getLightVelocity() * getTimeIncrement();

                    constexpr scalar_64 delta = std::min({step[0], step[1], step[2]});

                    ACCLIB_CASSERT_MSG(
                        step_limit_violation_check_your_simulation_param_file,
                        (cdt <= delta) && sizeof(T_DeferTag*) != 0);

                    return delta;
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
        struct SolverLabelTraits<::plasmasim::fields::emSchemes::CKC>
        {
            static PropertyTree get()
            {
                auto propertyList = ::plasmasim::fields::emSchemes::CKC::describeProperties();
                propertyList["name"].value = "CK";
                return propertyList;
            }
        };

    }
}
