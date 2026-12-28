
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"
#include "plasmasim/plugins/misc/ComponentLabels.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <acclib/static_assert.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

#include <cstdint>
#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                template<size_t T_axisIdx>
                struct MomentumPerVolume
                {
                    ACCLIB_CASSERT_MSG(
                        _error_valid_MomentumDensity_directions_are_0_to_2_for_X_to_Z__in_fileOutput_param,
                        (T_axisIdx >= 0) && (T_axisIdx < 3));

                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        constexpr scalar_64 unitCubeVolume = (sim.unit.length() * sim.unit.length() * sim.unit.length());
                        return sim.unit.mass() * sim.unit.speed() / unitCubeVolume;
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);
                        unitDimension.at(BaseUnitIndex::length) = -2.0;
                        unitDimension.at(BaseUnitIndex::mass) = 1.0;
                        unitDimension.at(BaseUnitIndex::time) = -1.0;
                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        auto const componentLabels = plugins::misc::makeComponentLabels(3);
                        return "momentumDensity/" + componentLabels[T_axisIdx];
                    }

                    template<typename T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };
            }
        }

        namespace traits
        {
            template<typename T_ParticleGroup, size_t T_axisIdx>
            struct SpeciesSuitableForSolver<T_ParticleGroup, particleFieldDerivation::projectedAttributes::MomentumPerVolume<T_axisIdx>>
            {
                using PageType = typename T_ParticleGroup::PageType;

                using NeededIdentifiers = MakeList_t<position<>, momentum>;

                using type = typename acclib::traits::CarriesIdentifiers<PageType, NeededIdentifiers>::type;
            };
        }
    }
}
