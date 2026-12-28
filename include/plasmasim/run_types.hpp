

#pragma once

#include "version.hpp"

#include <acclib/algorithms/TypePromotion.hpp>
#include <acclib/algorithms/TypeConvert.hpp>
#include <acclib/algorithms/math.hpp>
#include <acclib/math/math.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/traits/ComponentElementType.hpp>
#include <acclib/traits/GetPropertyTree.hpp>
#include <acclib/traits/ExchangeCount.hpp>

namespace plasmasim
{
    namespace floatPrecision
    {
        using floatingType = float;
    }

    namespace doublePrecision
    {
        using floatingType = double;
    }

    namespace math = acclib::math;
    using acclib::algorithms::precisionConvert::precisionConvert;
    template<typename ConvertedType, typename Type>
    using TypeConvert = acclib::algorithms::precisionConvert::TypeConvert<ConvertedType, Type>;

    using namespace acclib::algorithms::promotedType;
    using namespace acclib::traits;

}
