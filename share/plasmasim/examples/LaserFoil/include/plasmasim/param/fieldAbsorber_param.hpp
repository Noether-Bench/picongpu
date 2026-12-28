

#pragma once

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            constexpr uint32_t LAYER_DEPTH = 16;

            constexpr uint32_t LAYER_CELLS[3][2] = {
                {LAYER_DEPTH, LAYER_DEPTH},
                {LAYER_DEPTH, LAYER_DEPTH},
                {LAYER_DEPTH, LAYER_DEPTH}
            };

            namespace exponential
            {
                constexpr scalar_X DAMPING_RATE[3][2] = {
                    {1.0e-3, 1.0e-3},
                    {1.0e-3, 1.0e-3},
                    {1.0e-3, 1.0e-3}
                };
            }

            namespace pml
            {
                constexpr scalar_64 SIGMA_KAPPA_EXPONENT = 4.0;

                constexpr scalar_64 SIGMA_BASE_SI[3]
                    = {0.8 * (SIGMA_KAPPA_EXPONENT + 1.0) / (sim.si.getImpedance() * sim.si.getCellExtent().x()),
                       0.8 * (SIGMA_KAPPA_EXPONENT + 1.0) / (sim.si.getImpedance() * sim.si.getCellExtent().y()),
                       0.8 * (SIGMA_KAPPA_EXPONENT + 1.0) / (sim.si.getImpedance() * sim.si.getCellExtent().z())};

                constexpr scalar_64 SIGMA_PEAK_SCALE = 1.0;

                constexpr scalar_64 SIGMA_PEAK_SI[3]
                    = {SIGMA_BASE_SI[0] * SIGMA_PEAK_SCALE,
                       SIGMA_BASE_SI[1] * SIGMA_PEAK_SCALE,
                       SIGMA_BASE_SI[2] * SIGMA_PEAK_SCALE};

                constexpr scalar_64 KAPPA_PEAK[3] = {1.0, 1.0, 1.0};

                constexpr scalar_64 ALPHA_EXPONENT = 1.0;

                constexpr scalar_64 ALPHA_PEAK_SI[3] = {0.2, 0.2, 0.2};

            }
        }
    }
}
