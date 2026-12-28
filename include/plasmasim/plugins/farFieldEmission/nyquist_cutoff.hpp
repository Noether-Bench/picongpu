
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/particle_field_calc.hpp"
#include "plasmasim/plugins/farFieldEmission/param.hpp"
#include "plasmasim/plugins/farFieldEmission/particle.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            class NyquistCutoff : public DopplerDenominator
            {
            public:
                HOST_DEVICE_INLINE NyquistCutoff(vector_double const& n, KinematicSnapshot const& particle)
                {
                    auto const maxResolvableOmega = (PI - 0.01) / (sim.scaledUnits.getStepSize() * DopplerDenominator()(particle, n));
                    threshold = static_cast<scalar_X>(maxResolvableOmega * emissionBandLimit::BandLimitFraction);
                }

                HOST_DEVICE_INLINE NyquistCutoff() = default;

                HOST_DEVICE_INLINE bool check(scalar_X const angFreq) const
                {
                    return angFreq < threshold;
                }

            private:
                scalar_X threshold;
            };

        }
    }
}
