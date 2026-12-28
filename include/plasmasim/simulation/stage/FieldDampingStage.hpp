
#pragma once

#include "plasmasim/fields/sponge.hpp"

#include <acclib/Environment.hpp>

#include <boost/program_options/options_description.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class FieldDampingStage
            {
            public:
                void declareOptions(po::options_description& desc)
                {
                    desc.add_options()(
                        "boundaryDamper",
                        po::value<std::string>(&selectedKind),
                        std::string(
                            "Field sponge kind [exponential, pml] default: " + selectedKind
                            + ".\nWhen changing sponge, adjust parameters in fieldAbsorber_param.hpp")
                            .c_str());
                }

                void load()
                {
                    using namespace fields::sponge;
                    auto const kind = [this]
                    {
                        if(allAxesPeriodic())
                            return FieldEdgeDamping::Kind::None;
                        if(selectedKind == "exponential")
                            return FieldEdgeDamping::Kind::Exponential;
                        if(selectedKind == "pml")
                            return FieldEdgeDamping::Kind::Pml;
                        throw std::runtime_error("Unsupported field sponge type");
                    }();
                    AbsorberBuilder::get().assignKind(kind);
                }

            private:
                std::string selectedKind = "pml";

                bool allAxesPeriodic() const
                {
                    NdVector<AXES3> const periodicAxes
                        = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();
                    for(uint32_t axis = 0u; axis < spatialDims; axis++)
                        if(!periodicAxes[axis])
                            return false;
                    return true;
                }
            };

        }
    }
}
