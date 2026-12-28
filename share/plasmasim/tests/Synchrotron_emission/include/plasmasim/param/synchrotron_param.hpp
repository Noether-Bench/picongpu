

#pragma once

namespace plasmasim
{
    namespace particles
    {
        namespace photonEmission
        {
            namespace params
            {
                constexpr bool RecoilEnabled = false;


                constexpr scalar_64 photonEnergyThreshold = sim.scaledUnits.getReducedPlanck<scalar_64>() / sim.scaledUnits.getStepSize<scalar_64>();

                struct PhotonRateFunctionParams
                {
                    static constexpr scalar_64 logUpperBound = 7;

                    static constexpr uint32_t samplePointCount = 8096u;
                };

                struct ZqTableParams
                {
                    static constexpr uint64_t tableEntryCount = 512;
                    static constexpr scalar_64 zqPowerMin = -50;
                    static constexpr scalar_64 zqPowerMax = 10;
                };

                constexpr bool silenceRequirementWarning = false;

            }
        }
    }
}
