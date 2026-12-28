
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratch.hpp"
#include "plasmasim/fields/FieldScratch_kernel.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/traits/FieldGatherSchemeTrait.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/fields/operations/BorderAccumulate.hpp>
#include <acclib/fields/operations/GuardToBufferCopy.hpp>
#include <acclib/fields/tasks/FieldTaskBuilder.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/memory/buffers/GridStore.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>
#include <acclib/traits/GetTypeSerial.hpp>

#include <memory>
#include <string>

namespace plasmasim
{
    template<uint32_t REGION, class PageSolver, typename Filter = particles::filter::All, class SpeciesStore>
    inline void computeFieldScratchValue(FieldScratch& fieldScratch, SpeciesStore& ptclSpecies, uint32_t const)
    {
        using BlockRegion = TileDescription<
            typename TilingDesc::TileCellSize,
            typename PageSolver::LowerHalo,
            typename PageSolver::UpperHalo>;

        auto tiler = makeStepAreaTiler<REGION, 3>(ptclSpecies.cellDescriptor());
        typename SpeciesStore::ParticleSpeciesBoxType speciesDeviceBox = ptclSpecies.getDevicePtclBox();

        auto fieldScratchBox = fieldScratch.getDeviceView();
        PageSolver solver;
        using ParticleSelector = typename Filter ::template apply<SpeciesStore>::type;
        uint32_t const currentStep = Environment<>::get().RunDescription().getStepIndex();

        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
        auto globalIdSource = dc.get<IdAllocator>("nextJobId");

        auto unaryFilter = particles::filter::OneInputInterface<ParticleSelector>{currentStep, globalIdSource->getDeviceCounter()};

        do
        {
            ACCLIB_LOCKSTEP_KERNEL(KernelComputeTileCells<BlockRegion>{})
                .config(tiler.launchGridExtent(), speciesDeviceBox)(tiler, speciesDeviceBox, unaryFilter, solver, fieldScratchBox);
        } while(tiler.next());
    }

    template<uint32_t REGION, typename T_ModifierOperation, typename T_ModifierField, typename T_CellLayout>
    inline void modifyFieldScratchByField(
        FieldScratch& fieldScratch,
        T_CellLayout const& cellSetup,
        T_ModifierField& modifierField)
    {
        auto tiler = makeAreaTiler<REGION>(cellSetup);

        auto fieldScratchBox = fieldScratch.getDeviceView();
        auto const modifierBox = modifierField.getGridStorage().getDeviceStore().getAccessor();

        using Kernel = ApplyModifierKernel<T_ModifierOperation, TilingDesc::TileCellSize>;
        ACCLIB_LOCKSTEP_KERNEL(Kernel{}).config(
            tiler.launchGridExtent(),
            TileCellSize{})(tiler, fieldScratchBox, modifierBox);
    }

}
