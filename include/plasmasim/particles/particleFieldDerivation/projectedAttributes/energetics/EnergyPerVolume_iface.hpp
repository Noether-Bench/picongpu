
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <acclib/traits/FlagPresence.hpp>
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
                struct EnergyPerVolume
                {
                    static constexpr scalar_X reciprocalCellVolume
                        = scalar_X(1.0) / sim.scaledUnits.getCellExtent().componentProduct();

                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        constexpr scalar_64 unitCubeVolume = (sim.unit.length() * sim.unit.length() * sim.unit.length());
                        return sim.unit.energyScale() / unitCubeVolume;
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);
                        unitDimension.at(BaseUnitIndex::length) = -1.0;
                        unitDimension.at(BaseUnitIndex::mass) = 1.0;
                        unitDimension.at(BaseUnitIndex::time) = -2.0;

                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "cellEnergy";
                    }

                    template<class T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }

        namespace traits
        {
            template<typename T_ParticleGroup>
            struct SpeciesSuitableForSolver<T_ParticleGroup, particleFieldDerivation::projectedAttributes::EnergyPerVolume>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<weighting, position<>, momentum>;

                using SpeciesCarriesIdentifiers =
                    typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;

                using SpeciesCarriesFlags = typename acclib::traits::FlagPresence<PageType, relativeMass<>>::type;

                using type = acclib::mp_and<SpeciesCarriesIdentifiers, SpeciesCarriesFlags>;
            };
        }
    }
}
