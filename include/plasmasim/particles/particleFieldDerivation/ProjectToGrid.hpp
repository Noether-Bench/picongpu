
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratchOperations.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

#include <acclib/Environment.hpp>

#include <optional>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            template<uint32_t REGION, typename T_Scheme, typename T_ParticleGroup, typename T_Predicate>
            struct ProjectToGrid
            {
                HOST_INLINE std::optional<JobTicket> operator()(
                    FieldScratch& fieldScratch,
                    uint32_t const& currentStep,
                    uint32_t const& extraSlotIndex) const;
            };

            template<uint32_t REGION, typename T_ParticleGroup, typename T_Predicate, typename... T>
            struct ProjectToGrid<REGION, ComputeGridValuePerPage<T...>, T_ParticleGroup, T_Predicate>
            {
                HOST_INLINE std::optional<JobTicket> operator()(
                    FieldScratch& fieldScratch,
                    uint32_t const& currentStep,
                    uint32_t const& extraSlotIndex) const
                {
                    using FieldUpdater = ComputeGridValuePerPage<T...>;
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto speciesScratch = dc.get<T_ParticleGroup>(T_ParticleGroup::PageType::getName());

                    fieldScratch.getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType::create(0.0));
                    computeFieldScratchValue<REGION, FieldUpdater, T_Predicate>(fieldScratch, *speciesScratch, currentStep);
                    return fieldScratch.asyncExchange(eventHub::currentTransactionEvent());
                }
            };

            template<uint32_t REGION, typename T_ParticleGroup, typename T_Predicate, typename... T>
            struct ProjectToGrid<REGION, ChainedSolver<T...>, T_ParticleGroup, T_Predicate>
            {
                HOST_INLINE std::optional<JobTicket> operator()(
                    FieldScratch& fieldScratch1,
                    uint32_t const& currentStep,
                    uint32_t const& extraSlotIndex) const
                {
                    using SolverChain = ChainedSolver<T...>;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto fieldScratch2 = dc.get<FieldScratch>(FieldScratch::getSimDataId(extraSlotIndex));
                    auto speciesScratch = dc.get<T_ParticleGroup>(T_ParticleGroup::PageType::getName());
                    fieldScratch1.getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType::create(0.0));
                    fieldScratch2->getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType::create(0.0));

                    computeFieldScratchValue<REGION, typename SolverChain::PrimarySolver, T_Predicate>(
                        fieldScratch1,
                        *speciesScratch,
                        currentStep);
                    JobTicket fieldScratchEvent1 = fieldScratch1.asyncExchange(eventHub::currentTransactionEvent());
                    computeFieldScratchValue<REGION, typename SolverChain::SecondarySolver, T_Predicate>(
                        *fieldScratch2,
                        *speciesScratch,
                        currentStep);
                    JobTicket fieldScratchEvent2 = fieldScratch2->asyncExchange(eventHub::currentTransactionEvent());

                    eventHub::assignTransactionEvent(fieldScratchEvent1);
                    eventHub::assignTransactionEvent(fieldScratchEvent2);

                    modifyFieldScratchByField<REGION, typename SolverChain::CombineOperation>(
                        fieldScratch1,
                        speciesScratch->cellDescriptor(),
                        *fieldScratch2);
                    return std::nullopt;
                }
            };
        }
    }
}
