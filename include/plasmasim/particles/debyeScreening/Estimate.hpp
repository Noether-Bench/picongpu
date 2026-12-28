
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/debyeScreening/measure_kernel.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/buffers/HostDeviceStore.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/ReduceToAll.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace debyeScreening
        {
            template<typename T_ElectronLikeSpecies>
            HOST_INLINE Estimate
            measureLocalDebyeLength(TilingDesc const cellSetup, uint32_t const minMacroparticlesPerTileCell)
            {
                using ParticleBatch = typename T_ElectronLikeSpecies::PageType;
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto& electronSpecies = *(dc.get<T_ElectronLikeSpecies>(ParticleBatch::getName()));

                auto const tiler = acclib::makeAreaTiler<INNER + OUTER>(cellSetup);

                auto estimateBuffer = acclib::HostDeviceStore<Estimate, 1>{1u};
                auto hostResultBox = estimateBuffer.getHostStore().getAccessor();
                estimateBuffer.copyHostToDevice();
                auto kernel = DebyeMeasureKernel{};
                ACCLIB_LOCKSTEP_KERNEL(kernel).config(tiler.launchGridExtent(), electronSpecies)(
                    tiler,
                    electronSpecies.getDevicePtclBox(),
                    minMacroparticlesPerTileCell,
                    estimateBuffer.getDeviceStore().getAccessor());
                estimateBuffer.downloadToHost();

                eventHub::currentTransactionEvent().awaitTaskDone();
                return hostResultBox(0);
            }

            template<typename T_ElectronLikeSpecies>
            HOST_INLINE Estimate
            reduceGlobalDebyeLength(TilingDesc const cellSetup, uint32_t const minMacroparticlesPerTileCell)
            {
                auto rankEstimate
                    = measureLocalDebyeLength<T_ElectronLikeSpecies>(cellSetup, minMacroparticlesPerTileCell);
                auto totalEstimate = Estimate{};
                acclib::mpi::MPISubgroupReducer reduce;
                reduce(
                    acclib::math::operation::Add(),
                    &totalEstimate.numUsedTileCells,
                    &rankEstimate.numUsedTileCells,
                    1,
                    acclib::mpi::reductionStrategies::ReduceToAll());
                reduce(
                    acclib::math::operation::Add(),
                    &totalEstimate.numFailingTileCells,
                    &rankEstimate.numFailingTileCells,
                    1,
                    acclib::mpi::reductionStrategies::ReduceToAll());
                reduce(
                    acclib::math::operation::Add(),
                    &totalEstimate.accumWeighting,
                    &rankEstimate.accumWeighting,
                    1,
                    acclib::mpi::reductionStrategies::ReduceToAll());
                reduce(
                    acclib::math::operation::Add(),
                    &totalEstimate.accumTempKeV,
                    &rankEstimate.accumTempKeV,
                    1,
                    acclib::mpi::reductionStrategies::ReduceToAll());
                reduce(
                    acclib::math::operation::Add(),
                    &totalEstimate.accumDebyeLength,
                    &rankEstimate.accumDebyeLength,
                    1,
                    acclib::mpi::reductionStrategies::ReduceToAll());
                return totalEstimate;
            }

        }
    }
}
