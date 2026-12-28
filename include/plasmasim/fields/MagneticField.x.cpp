

#include "plasmasim/fields/MagneticField.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/ElectroMagFieldBase.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/traits/HaloOf.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <string>
#include <type_traits>
#include <vector>

namespace plasmasim
{
    MagneticField::MagneticField(TilingDesc const& cellSetup)
        : fields::ElectroMagFieldBase(
              cellSetup,
              getName(),
              traits::LowerExtentOf<fields::FieldUpdater, MagneticField>::type::toRuntimeVector(),
              traits::UpperExtentOf<fields::FieldUpdater, MagneticField>::type::toRuntimeVector())
    {
    }

    MagneticField::SiUnitVector MagneticField::getSiUnit()
    {
        return SiUnitVector{sim.unit.bFieldScale(), sim.unit.bFieldScale(), sim.unit.bFieldScale()};
    }

    std::vector<scalar_64> MagneticField::getSiDimension()
    {
        std::vector<scalar_64> unitDimension(7, 0.0);
        unitDimension.at(BaseUnitIndex::mass) = 1.0;
        unitDimension.at(BaseUnitIndex::time) = -2.0;
        unitDimension.at(BaseUnitIndex::ampereIndex) = -1.0;
        return unitDimension;
    }

    std::string MagneticField::getName()
    {
        return "B";
    }

}
