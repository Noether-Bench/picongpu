
#pragma once

#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/background/cellSweep.hpp"
#include "plasmasim/fields/background/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/type/Region.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class BackgroundCurrentStage : public IManagedData
            {
            public:
                BackgroundCurrentStage(TilingDesc const cellSetup) : cellSetup(cellSetup)
                {
                }

                void operator()(uint32_t const step) const
                {
                    if(ExternalCurrentJ::activated)
                    {
                        using namespace acclib;
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                        using BackgroundCurrentStage = cellSweep::CellSweep<type::INNER + type::OUTER>;
                        BackgroundCurrentStage backgroundCurrentStage(cellSetup);
                        backgroundCurrentStage(
                            &currentDensityField,
                            acclib::math::operation::Add(),
                            ExternalCurrentJ(currentDensityField.getSiUnit()),
                            step);
                    }
                }

                static std::string getName()
                {
                    return "BackgroundCurrentStage";
                }

                void synchronize() override {};

                DatasetKey getSimDataId() override
                {
                    return getName();
                }

            private:
                TilingDesc cellSetup;
            };

        }
    }
}
