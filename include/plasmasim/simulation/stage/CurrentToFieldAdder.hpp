
#pragma once

#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/fields/smoothing/CurrentSmoother.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dataHandling/IManagedData.hpp>
#include <acclib/dimensions/NdVector.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/type/Region.hpp>

#include <boost/program_options/options_description.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class CurrentToFieldAdder : public IManagedData
            {
            public:
                void declareOptions(po::options_description& desc)
                {
                    auto const options = std::string{"[none"} + ((!(ambientCurrentActive) ? (", binomial") : (""))) + "]";
                    desc.add_options()(
                        "currentFilter",
                        po::value<std::string>(&selectedKind),
                        (std::string{"Current interpolation kind "} + options + " default: " + selectedKind).c_str());
                }

                void init()
                {
                    using namespace fields::currentFilter;
                    auto& interpolation = CurrentSmoother::get();
                    if(selectedKind == "none")
                        interpolation.kind = CurrentSmoother::Kind::None;
                    else if(selectedKind == "binomial")
                    {
                        if(ambientCurrentActive)
                            throw std::runtime_error(
                                "With current background enabled, only None current interpolation is allowed");
                        interpolation.kind = CurrentSmoother::Kind::StencilSmoother;
                    }
                    else
                        throw std::runtime_error("Unsupported current interpolation type");
                }

                void operator()(uint32_t const step, fields::FieldUpdater& fieldUpdater) const
                {
                    using namespace acclib;
                    using CurrentFlaggedSpecies =
                        typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, current<>>::type;
                    auto const numCurrentDepositingSpecies = acclib::mp_size<CurrentFlaggedSpecies>::value;
                    auto const anySpeciesDepositsCurrent = numCurrentDepositingSpecies > 0;
                    if (!(anySpeciesDepositsCurrent)) {
                        if(ambientCurrentActive)
                        {
                            fieldUpdater.accumulateCurrent<type::INNER + type::OUTER>();
                        }
                    } else {
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto& currentDensityField = *dc.get<CurrentField>(CurrentField::getName());
                        auto currentCommEvent = currentDensityField.asyncExchange(eventHub::currentTransactionEvent());
                        auto& interpolation = fields::currentFilter::CurrentSmoother::get();
                        auto const interpLowerExtent = interpolation.lowerStencilReach();
                        auto const interpUpperExtent = interpolation.upperStencilReach();

                        if(interpLowerExtent == NdVector<spatialDims>::create(0)
                           && interpUpperExtent == NdVector<spatialDims>::create(0))
                        {
                            fieldUpdater.accumulateCurrent<type::INNER>();
                            eventHub::assignTransactionEvent(currentCommEvent);
                            fieldUpdater.accumulateCurrent<type::OUTER>();
                        }
                        else
                        {
                            eventHub::assignTransactionEvent(currentCommEvent);
                            fieldUpdater.accumulateCurrent<type::INNER + type::OUTER>();
                        }
                    }
                }

                static std::string getName()
                {
                    return "CurrentToFieldAdder";
                }

                void synchronize() override {};

                DatasetKey getSimDataId() override
                {
                    return getName();
                }

            private:
                std::string selectedKind = "none";

                static constexpr auto ambientCurrentActive = ExternalCurrentJ::activated;
            };

        }
    }
}
