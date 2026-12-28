
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <acclib/traits/CarriesIdentifiers.hpp>

#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                struct MacroParticleCount
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        return 1.0;
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);

                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "macroParticleCounter";
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }
    }
}
