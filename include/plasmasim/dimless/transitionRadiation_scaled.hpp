
#pragma once

#include <acclib/static_assert.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            namespace uniformFrequencies
            {
                constexpr scalar_X freqMin = SI::freqMin * sim.unit.time();
                constexpr scalar_X freqMax = SI::freqMax * sim.unit.time();
                constexpr scalar_X omegaStep
                    = (scalar_X) ((freqMax - freqMin) / (scalar_X) (numFreqSamples - 1));

                constexpr unsigned int omegaPerBlock = numPageSlots;
                constexpr unsigned int omegaBlocks = numFreqSamples / omegaPerBlock;
            }

            namespace logSpacedFrequencies
            {
                constexpr scalar_X freqMin = (SI::freqMin * sim.unit.time());
                constexpr scalar_X freqMax = (SI::freqMax * sim.unit.time());

                constexpr unsigned int omegaPerBlock = numPageSlots;
                constexpr unsigned int omegaBlocks = numFreqSamples / omegaPerBlock;
            }

            namespace tabulatedFrequencies
            {
                constexpr unsigned int omegaPerBlock = numPageSlots;
                constexpr unsigned int omegaBlocks = numFreqSamples / omegaPerBlock;
            }
        }
    }
}

#include "plasmasim/plugins/transitionEmission/freqGrids/EvenlySpacedFrequencies.hpp"
#include "plasmasim/plugins/transitionEmission/freqGrids/ExplicitFrequencies.hpp"
#include "plasmasim/plugins/transitionEmission/freqGrids/LogSpacedFrequencies.hpp"
