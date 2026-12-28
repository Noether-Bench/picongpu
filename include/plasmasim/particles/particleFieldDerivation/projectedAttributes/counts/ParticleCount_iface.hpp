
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
                struct Counter
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        return sim.unit.nominalNumParticlesPerMacroParticle();
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);

                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "normalizedWeighting";
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }

        namespace traits
        {
            template<typename T_ParticleGroup>
            struct SpeciesSuitableForSolver<T_ParticleGroup, particleFieldDerivation::projectedAttributes::Counter>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting>;

                using type = typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;
            };
        }
    }
}
