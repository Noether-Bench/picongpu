
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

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
                struct BoundElectronPerVolume
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        constexpr scalar_64 UNIT_CUBE_VOLUME = sim.unit.length() * sim.unit.length() * sim.unit.length();
                        return sim.unit.nominalNumParticlesPerMacroParticle() / UNIT_CUBE_VOLUME;
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);
                        unitDimension.at(BaseUnitIndex::length) = -3.0;

                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "boundElectronPerVolume";
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }

        namespace traits
        {
            template<typename T_ParticleGroup>
            struct SpeciesSuitableForSolver<T_ParticleGroup, particleFieldDerivation::projectedAttributes::BoundElectronPerVolume>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting, position<>, heldElectrons>;

                using type = typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;
            };
        }
    }
}
