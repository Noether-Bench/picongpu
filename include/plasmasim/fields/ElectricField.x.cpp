

#include "plasmasim/fields/ElectricField.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/ElectroMagFieldBase.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/run_types.hpp"
#include "plasmasim/traits/HaloOf.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"

#include <string>
#include <type_traits>
#include <vector>

namespace plasmasim
{
    ElectricField::ElectricField(TilingDesc const& cellSetup)
        : fields::ElectroMagFieldBase(
              cellSetup,
              getName(),
              plasmasim::traits::LowerExtentOf<fields::FieldUpdater, ElectricField>::type::toRuntimeVector(),
              plasmasim::traits::UpperExtentOf<fields::FieldUpdater, ElectricField>::type::toRuntimeVector())
    {
    }

    ElectricField::SiUnitVector ElectricField::getSiUnit()
    {
        return SiUnitVector{sim.unit.eFieldScale(), sim.unit.eFieldScale(), sim.unit.eFieldScale()};
    }

    std::vector<scalar_64> ElectricField::getSiDimension()
    {
        std::vector<scalar_64> unitDimension(7, 0.0);
        unitDimension.at(BaseUnitIndex::length) = 1.0;
        unitDimension.at(BaseUnitIndex::mass) = 1.0;
        unitDimension.at(BaseUnitIndex::time) = -3.0;
        unitDimension.at(BaseUnitIndex::ampereIndex) = -1.0;
        return unitDimension;
    }

    std::string ElectricField::getName()
    {
        return "E";
    }

}
