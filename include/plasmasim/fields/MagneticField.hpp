
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/ElectroMagFieldBase.hpp"

#include <acclib/algorithms/TypePromotion.hpp>

#include <string>
#include <vector>

namespace plasmasim
{
    class MagneticField : public fields::ElectroMagFieldBase
    {
    public:
        MagneticField(TilingDesc const& cellSetup);

        using SiUnitVector = promotedType<scalar_64, ValueType>::type;

        static SiUnitVector getSiUnit();

        static std::vector<scalar_64> getSiDimension();

        static std::string getName();
    };

}
