
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/background/cellSweep.hpp"
#include "plasmasim/fields/background/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/type/Region.hpp>

#include <boost/program_options.hpp>

#include <cstdint>
#include <memory>
#include <stdexcept>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            namespace detail
            {
                enum class FieldCopyMode
                {
                    None,
                    Keep
                };

                template<typename T_GridQuantity, typename T_AmbientSource>
                class AmbientFieldOperator
                {
                public:
                    using Field = T_GridQuantity;

                    using AmbientFieldStage = T_AmbientSource;

                    AmbientFieldOperator(TilingDesc const cellSetup, FieldCopyMode const copyMode)
                        : isEnabled(AmbientFieldStage::AffectsParticlePush)
                        , copyMode(copyMode)
                        , restoreFromFieldCopy(false)
                        , cellSetup(cellSetup)
                    {
                        if(isEnabled && copyMode == FieldCopyMode::Keep)
                        {
                            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                            auto field = dc.get<Field>(Field::getName());
                            auto const& jGridHandle = field->getGridStorage();
                            fieldCopyBuffer = acclib::cloneOnDevice(jGridHandle.getDeviceStore());
                        }
                    }

                    void add(uint32_t const step)
                    {
                        if(!isEnabled)
                            return;
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto& field = *dc.get<Field>(Field::getName());
                        if(copyMode == FieldCopyMode::Keep)
                        {
                            auto& jGridHandle = field.getGridStorage();
                            fieldCopyBuffer->uploadFrom(jGridHandle.getDeviceStore());
                            restoreFromFieldCopy = true;
                        }
                        apply(step, acclib::math::operation::Add(), field);
                    }

                    void subtract(uint32_t const step)
                    {
                        if(!isEnabled)
                            return;
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto& field = *dc.get<Field>(Field::getName());
                        if(restoreFromFieldCopy)
                        {
                            auto& jGridHandle = field.getGridStorage();
                            jGridHandle.getDeviceStore().uploadFrom(*fieldCopyBuffer);
                            restoreFromFieldCopy = false;
                        }
                        else
                            apply(step, acclib::math::operation::Sub(), field);
                    }

                private:
                    bool isEnabled;

                    FieldCopyMode copyMode;

                    bool restoreFromFieldCopy;

                    using DeviceStore = typename Field::Buffer::DeviceSideStore;

                    std::unique_ptr<DeviceStore> fieldCopyBuffer;

                    TilingDesc const cellSetup;

                    template<typename T_Callable>
                    void apply(uint32_t const step, T_Callable functor, Field& field)
                    {
                        constexpr auto area = INNER + OUTER + GHOST_REGION;
                        using CellwiseEvaluator = cellSweep::CellSweep<area>;
                        CellwiseEvaluator cellwiseRunner(cellSetup);
                        cellwiseRunner(&field, functor, AmbientFieldStage(field.getSiUnit()), step);
                    }
                };
            }

            class AmbientFieldStage : public IManagedData
            {
            public:
                void declareOptions(po::options_description& desc)
                {
                    desc.add_options()(
                        "backgroundFieldStage.keepFieldCopies",
                        po::value<bool>(&keepFieldCopies)->zero_tokens(),
                        "duplicate E and B field storage inside field background to improve its performance "
                        "and potentially avoid some numerical noise at cost of using more memory, "
                        "only affects the fields with activated background")(
                        "backgroundFieldStage.includedInPlugins",
                        po::value<bool>(&includedInPlugins)->default_value(true),
                        "enable the field background to be seen by the plugins")(
                        "backgroundFieldStage.includedInDumps",
                        po::value<bool>(&includedInDumps)->default_value(true),
                        "enable the field background to be included in dumps (incl. savedSteps).");
                }

                void init(TilingDesc const cellSetup)
                {
                    auto const copyMode = keepFieldCopies ? detail::FieldCopyMode::Keep : detail::FieldCopyMode::None;
                    electricAmbientOp = std::make_unique<ElectricAmbientOp>(cellSetup, copyMode);
                    magneticAmbientOp = std::make_unique<MagneticAmbientOp>(cellSetup, copyMode);
                }

                void enable(uint32_t const step)
                {
                    if(!ambientApplied)
                    {
                        add(step);
                        ambientApplied = true;
                    }
                }

                void disable(uint32_t const step)
                {
                    if(ambientApplied)
                    {
                        subtract(step);
                        ambientApplied = false;
                    }
                }

                void applyPluginInclusion(uint32_t const step)
                {
                    includedInPlugins ? enable(step) : disable(step);
                }

                void applyDumpInclusion(uint32_t const step)
                {
                    includedInDumps ? enable(step) : disable(step);
                }

                void restart(bool const priorDumpEnabled)
                {
                    if(priorDumpEnabled)
                    {
                        ambientApplied = true;
                    }
                }

                bool isIncludedInDumps() const
                {
                    return includedInDumps;
                }

                DatasetKey getSimDataId() override
                {
                    return "AmbientFieldStage";
                }

                void synchronize() override {};

            private:
                void add(uint32_t const step)
                {
                    verifyInitialized();
                    electricAmbientOp->add(step);
                    magneticAmbientOp->add(step);
                }

                void subtract(uint32_t const step)
                {
                    verifyInitialized();
                    electricAmbientOp->subtract(step);
                    magneticAmbientOp->subtract(step);
                }

                void verifyInitialized() const
                {
                    if(!electricAmbientOp || !magneticAmbientOp)
                        throw std::runtime_error("simulation::stage::AmbientFieldStage used without init() called");
                }

                using ElectricAmbientOp = detail::AmbientFieldOperator<ElectricField, ExternalFieldE>;

                std::unique_ptr<ElectricAmbientOp> electricAmbientOp;

                using MagneticAmbientOp = detail::AmbientFieldOperator<MagneticField, ExternalFieldB>;

                std::unique_ptr<MagneticAmbientOp> magneticAmbientOp;

                bool keepFieldCopies = false;

                bool includedInPlugins{true};
                bool includedInDumps{true};
                bool ambientApplied{false};
            };

        }
    }
}
