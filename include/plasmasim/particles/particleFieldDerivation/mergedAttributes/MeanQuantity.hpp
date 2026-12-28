
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/MeanQuantity_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/UsesWeighting.hpp"

#include <limits>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace mergedAttributes
            {
                template<typename T_Executor>
                HOST_DEVICE_INLINE void MeanNormalizeOperation::operator()(
                    T_Executor const& worker,
                    vec1_X& dst,
                    vec1_X const& accumulatedDensity) const
                {
                    if(accumulatedDensity[0] * static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle())
                           * sim.scaledUnits.getCellExtent().componentProduct()
                       <= std::numeric_limits<scalar_X>::min())
                    {
                        dst = vec1_X{0.0};
                    }
                    else
                    {
                        dst /= accumulatedDensity * static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle())
                               * sim.scaledUnits.getCellExtent().componentProduct();
                    }
                }

                template<typename T_DerivedQuantity>
                struct MeanQuantityDescription
                {
                    ACCLIB_CASSERT_MSG(
                        _error_mean_quantity_only_supports_weighted_quantities_check_trait_UsesWeighting,
                        projectedAttributes::UsesWeighting<T_DerivedQuantity>::value);

                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        return T_DerivedQuantity().getSiUnit();
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        return T_DerivedQuantity().getSiDimension();
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "Average_" + T_DerivedQuantity().getName();
                    }
                };

            }
        }
    }
}
