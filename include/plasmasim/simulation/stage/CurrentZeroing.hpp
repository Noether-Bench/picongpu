
#pragma once

#include "plasmasim/fields/CurrentField.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            struct CurrentZeroing
            {
                void operator()(uint32_t const) const
                {
                    using namespace acclib;
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                    CurrentField::ValueType zeroCurrentValue(CurrentField::ValueType::create(0._X));
                    currentDensityField.assign(zeroCurrentValue);
                }
            };

        }
    }
}
