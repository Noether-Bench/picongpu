
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/MeanQuantity_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/InvScreeningLengthSquared_iface.hpp"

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
                HOST_DEVICE_INLINE scalar_X screeningPrefactor()
                {
                    return (3.0_X / 2.0_X) * (1.0_X / sim.scaledUnits.getPermittivity());
                }

                template<typename T_Backend>
                HOST_DEVICE_INLINE void InvScreeningLengthSquaredOperation::operator()(
                    T_Backend const& acc,
                    vec1_X& chargePerCellVolume,
                    vec1_X const& cellEnergy) const
                {
                    scalar_X& cellCharge = chargePerCellVolume[0];
                    scalar_X const energyInCell = cellEnergy[0];
                    constexpr scalar_X tiny = std::numeric_limits<scalar_X>::min();

                    if(math::abs(cellCharge) <= tiny)
                        cellCharge = 0;
                    else if(energyInCell <= tiny)
                        cellCharge = std::numeric_limits<scalar_X>::infinity();
                    else
                        cellCharge = screeningPrefactor() * cellCharge * cellCharge / energyInCell;
                }

                struct InvScreeningLengthSquaredDescription
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const
                    {
                        return 1.0 / (sim.unit.length() * sim.unit.length());
                    }

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);
                        unitDimension.at(BaseUnitIndex::length) = -2.0;

                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "invSquaredScreenLength";
                    }
                };

            }
        }
    }
}
