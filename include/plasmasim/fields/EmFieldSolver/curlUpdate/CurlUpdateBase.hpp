
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurrentFeeder.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlUpdate_kernel.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/sponge.hpp"
#include "plasmasim/fields/sponge/pml/Pml.hpp"
#include "plasmasim/fields/smoothing/CurrentSmoother.hpp"
#include "plasmasim/fields/injectedFieldModule/FieldUpdater.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/mappings/kernel/AreaTiling.hpp>

#include <cstdint>
#include <memory>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace curlStep
            {
                template<typename T_ECurlOp, typename T_BCurlOp>
                class CurlBase
                {
                public:
                    using ForwardCurl = T_ECurlOp;

                    using BackwardCurl = T_BCurlOp;

                    CurlBase(TilingDesc const cellSetup)
                        : cellSetup(cellSetup)
                        ,
                        damperImpl(fields::sponge::AbsorberBase::getActiveBase(cellSetup))
                    {
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        electricField = dc.get<ElectricField>(ElectricField::getName());
                        magneticField = dc.get<MagneticField>(MagneticField::getName());
                    }

                protected:
                    static constexpr auto stepDuration = getTimeIncrement();

                    void preCurrentUpdate(scalar_X const currentStep)
                    {
                        stepBSecondPass<INNER + OUTER>(currentStep);
                        auto injectedFieldSolver = fields::injectedFieldModule::FieldUpdater{cellSetup};
                        injectedFieldSolver.stepBPass(currentStep);
                        JobTicket commEventB = magneticField->asyncExchange(eventHub::currentTransactionEvent());
                        injectedFieldSolver.stepE(currentStep + 0.5_X * stepDuration / sim.scaledUnits.getStepSize());
                        stepE<INNER>(currentStep);
                        eventHub::assignTransactionEvent(commEventB);
                        stepE<OUTER>(currentStep);
                    }

                    template<uint32_t T_region, typename T_CurrentFieldBox>
                    void accumulateCurrentImpl(T_CurrentFieldBox currentDataBox, scalar_X const boostCoefficient)
                    {
                        auto const currentAccumulator = CurrentFeeder<T_region>{cellSetup};
                        auto const kind = currentFilter::CurrentSmoother::get().kind;
                        if(kind == currentFilter::CurrentSmoother::Kind::None)
                            currentAccumulator(currentDataBox, currentFilter::None{}, boostCoefficient);
                        else
                            currentAccumulator(currentDataBox, currentFilter::StencilSmoother{}, boostCoefficient);
                    }

                    void postCurrentUpdate(scalar_X const currentStep)
                    {
                        applyExponentialDamping(currentStep, electricField->getDeviceView());

                        auto injectedFieldSolver = fields::injectedFieldModule::FieldUpdater{cellSetup};
                        injectedFieldSolver.stepBPass(currentStep + stepDuration / sim.scaledUnits.getStepSize());

                        JobTicket commEventE = electricField->asyncExchange(eventHub::currentTransactionEvent());

                        stepBFirstPass<INNER>(currentStep);
                        eventHub::assignTransactionEvent(commEventE);
                        stepBFirstPass<OUTER>(currentStep);

                        applyExponentialDamping(currentStep, magneticField->getDeviceView());

                        JobTicket commEventB = magneticField->asyncExchange(eventHub::currentTransactionEvent());
                        eventHub::assignTransactionEvent(commEventB);
                    }

                private:
                    template<typename T_FieldView>
                    void applyExponentialDamping(scalar_X const currentStep, T_FieldView fieldView)
                    {
                        auto& sponge = sponge::FieldEdgeDamping::get();
                        if(sponge.getAbsorberKind() == sponge::FieldEdgeDamping::Kind::Exponential)
                        {
                            auto& expDamper = damperImpl.asExpDampingImpl();
                            expDamper.run(currentStep, fieldView);
                        }
                    }

                    template<typename T_StencilOperator>
                    using StencilBlockLayout = acclib::TileDescription<
                        TileCellSize,
                        typename plasmasim::traits::LowerExtentOf<T_StencilOperator>::type,
                        typename plasmasim::traits::UpperExtentOf<T_StencilOperator>::type>;

                    template<typename T_Tiler, typename T_FieldStepOp, typename T_SourceView, typename T_TargetView>
                    void launchFieldStep(
                        T_Tiler const& tiler,
                        T_FieldStepOp const& fieldStepOp,
                        T_SourceView sourceView,
                        T_TargetView targetView)
                    {
                        ACCLIB_LOCKSTEP_KERNEL(curlStep::FieldStepKernel{})
                            .config(tiler.launchGridExtent(), TileCellSize{})(tiler, fieldStepOp, sourceView, targetView);
                    }

                    template<uint32_t T_Region>
                    void stepBFirstPass(scalar_X const currentStep)
                    {
                        stepBPass<T_Region>(currentStep, sponge::pml::SplitFieldUpdate::Advance);
                    }

                    template<uint32_t T_Region>
                    void stepBSecondPass(scalar_X const currentStep)
                    {
                        stepBPass<T_Region>(currentStep, sponge::pml::SplitFieldUpdate::Hold);
                    }

                    template<uint32_t T_Region>
                    void stepBPass(scalar_X const currentStep, sponge::pml::SplitFieldUpdate const splitFieldUpdate)
                    {
                        auto const tiler = acclib::makeAreaTiler<T_Region>(cellSetup);

                        auto& sponge = sponge::FieldEdgeDamping::get();
                        if(sponge.getAbsorberKind() == sponge::FieldEdgeDamping::Kind::Pml)
                        {
                            auto& layerDamper = damperImpl.asMatchedLayerImpl();
                            auto const fieldStepOp
                                = layerDamper.template getBHalfStepUpdater<ForwardCurl>(currentStep, splitFieldUpdate);
                            launchFieldStep(tiler, fieldStepOp, electricField->getDeviceView(), magneticField->getDeviceView());
                        }
                        else
                        {
                            launchFieldStep(
                                tiler,
                                curlStep::BHalfStepOp<ForwardCurl>{},
                                electricField->getDeviceView(),
                                magneticField->getDeviceView());
                        }
                    }

                    template<uint32_t T_Region>
                    void stepE(scalar_X currentStep)
                    {
                        auto const tiler = acclib::makeAreaTiler<T_Region>(cellSetup);

                        auto& sponge = sponge::FieldEdgeDamping::get();
                        if(sponge.getAbsorberKind() == sponge::FieldEdgeDamping::Kind::Pml)
                        {
                            auto& layerDamper = damperImpl.asMatchedLayerImpl();
                            auto const fieldStepOp = layerDamper.template getEStepUpdater<BackwardCurl>(currentStep);
                            launchFieldStep(tiler, fieldStepOp, magneticField->getDeviceView(), electricField->getDeviceView());
                        }
                        else
                        {
                            launchFieldStep(
                                tiler,
                                curlStep::EStepOp<BackwardCurl>{},
                                magneticField->getDeviceView(),
                                electricField->getDeviceView());
                        }
                    }

                    TilingDesc const cellSetup;
                    std::shared_ptr<ElectricField> electricField;
                    std::shared_ptr<MagneticField> magneticField;

                    fields::sponge::AbsorberBase& damperImpl;
                };
            }
        }
    }
}
