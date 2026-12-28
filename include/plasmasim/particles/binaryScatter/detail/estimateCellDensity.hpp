
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/detail/CellParticleList.hpp"

namespace plasmasim::particles::binaryScatter::detail
{
    template<typename T_CellView>
    DEVICE_INLINE scalar_X sumCellWeighting(T_CellView const& cellView)
    {
        uint32_t const numPtclInCell = cellView.size();
        scalar_X speciesDensity(0.0);
        for(uint32_t ptclIdx = 0; ptclIdx < numPtclInCell; ptclIdx++)
        {
            auto particle = cellView[ptclIdx];
            speciesDensity += particle[weighting_];
        }
        return speciesDensity;
    }

    template<
        typename T_PagePtr,
        typename T_Executor,
        typename T_CellLoop,
        typename T_CellParticleListArray,
        typename T_ValueArray,
        typename T_Predicate>
    DEVICE_INLINE void estimateCellDensity(
        T_Executor const& worker,
        T_CellLoop cellLoop,
        T_CellParticleListArray& cellPtclLists,
        T_Predicate& filter,
        T_ValueArray& perCellDensity)
    {
        auto const cellVolume = sim.scaledUnits.getCellExtent().componentProduct();
        cellLoop(
            [&](uint32_t const linearIdx)
            {
                scalar_X const speciesDensity = sumCellWeighting(cellPtclLists.getCellView(linearIdx));
                perCellDensity[linearIdx] = speciesDensity / cellVolume;
            });
    }
}
