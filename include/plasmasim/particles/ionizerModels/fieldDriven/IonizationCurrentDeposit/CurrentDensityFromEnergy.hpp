
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            struct CurrentDensityFromEnergy
            {
                HOST_DEVICE_INLINE vec3_X operator()(vec3_X const eFieldScale, scalar_X const fieldEnergyDrawn)
                {
                    vec3_X const energyAlongField
                        = fieldEnergyDrawn * eFieldScale / acclib::math::euclideanNormSq(eFieldScale);
                    return perCellAndStep(energyAlongField);
                }

            private:
                HOST_DEVICE_INLINE static vec3_X perCellAndStep(vec3_X const value)
                {
                    return value / sim.scaledUnits.getStepSize() / sim.scaledUnits.getCellExtent().componentProduct();
                }
            };
        }
    }
}
