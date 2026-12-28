
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurrentFeeder_kernel.hpp"
#include "plasmasim/fields/smoothing/CurrentSmoother.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>

#include <cstdint>

namespace plasmasim::fields::emSchemes
{
    template<uint32_t T_region>
    struct CurrentFeeder
    {
        CurrentFeeder(TilingDesc const cellSetup) : cellSetup(cellSetup)
        {
        }

        template<typename T_CurrentFieldBox, typename T_CurrentInterpolator>
        HOST_INLINE void operator()(
            T_CurrentFieldBox currentDataBox,
            T_CurrentInterpolator currentInterpolator,
            scalar_X boostCoefficient) const
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto electricField = dc.get<ElectricField>(ElectricField::getName());
            auto magneticField = dc.get<MagneticField>(MagneticField::getName());
            auto const tiler = makeAreaTiler<T_region>(cellSetup);

            ACCLIB_LOCKSTEP_KERNEL(KernelFeedCurrent{})
                .config(tiler.launchGridExtent(), TileCellSize{})(
                    electricField->getDeviceView(),
                    magneticField->getDeviceView(),
                    currentDataBox,
                    currentInterpolator,
                    boostCoefficient,
                    tiler);
        }

    private:
        TilingDesc const cellSetup;
    };

}
