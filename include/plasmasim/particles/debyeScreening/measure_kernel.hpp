
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/frame/ChargeTrait.hpp"
#include "plasmasim/traits/frame/MassAccessor.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace debyeScreening
        {
            struct Estimate
            {
                uint32_t numUsedTileCells = 0u;

                uint32_t numFailingTileCells = 0u;

                scalar_64 accumWeighting = 0.0;

                scalar_64 accumTempKeV = 0.0;

                scalar_64 accumDebyeLength = 0.0;
            };

            struct TileCellMoments
            {
                scalar_64 accumWeighting;
                vec3_64 momentumSpread;
            };

            struct MomentSums
            {
                scalar_64 weighting;
                vec3_64 momentum;
                vec3_64 momentumSq;
            };

            struct DebyeMeasureKernel
            {
                template<typename T_Executor, typename T_Tiling, typename T_ElectronDataBox, typename T_ResultDataBox>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_Tiling tiler,
                    T_ElectronDataBox const electronDataBox,
                    uint32_t const minMacroparticlesPerTileCell,
                    T_ResultDataBox resultDataBox) const
                {
                    auto const tilecellIdx = tiler.getTileCellIndex(worker.blockDomainIndexND());
                    auto& tilecell = electronDataBox.getTileCell(tilecellIdx);
                    if(tilecell.getParticleTotal() >= minMacroparticlesPerTileCell)
                        process(worker, tilecellIdx, electronDataBox, resultDataBox);
                }

            private:
                template<typename T_Executor, typename T_ElectronDataBox, typename T_ResultDataBox>
                DEVICE_INLINE void process(
                    T_Executor const& worker,
                    acclib::NdVector<spatialDims> const tilecellIdx,
                    T_ElectronDataBox const electronDataBox,
                    T_ResultDataBox resultDataBox) const
                {
                    auto const laneSums = sumLaneMoments(worker, electronDataBox, tilecellIdx);

                    ACCLIB_SMEM(worker, tilecellAccumWeighting, scalar_64);
                    ACCLIB_SMEM(worker, tilecellAccumMomentum, vec3_64);
                    ACCLIB_SMEM(worker, tilecellAccumMomentumSq, vec3_64);
                    auto onlyLeader = workerTeam::makeLeader(worker);
                    onlyLeader(
                        [&]()
                        {
                            tilecellAccumWeighting = scalar_64(0.0);
                            tilecellAccumMomentum = vec3_64::create(0.0);
                            tilecellAccumMomentumSq = vec3_64::create(0.0);
                        });
                    worker.sync();
                    addToTileCell(worker, laneSums, tilecellAccumWeighting, tilecellAccumMomentum, tilecellAccumMomentumSq);
                    worker.sync();
                    onlyLeader(
                        [&]()
                        {
                            auto const mean = tilecellAccumMomentum / tilecellAccumWeighting;
                            auto const variance = math::max(
                                vec3_64::create(0.0),
                                tilecellAccumMomentumSq / tilecellAccumWeighting - mean * mean);
                            check(
                                worker,
                                tilecellIdx,
                                TileCellMoments{tilecellAccumWeighting, variance},
                                electronDataBox,
                                resultDataBox);
                        });
                }

                template<typename T_Executor, typename T_ElectronDataBox>
                DEVICE_INLINE static MomentSums sumLaneMoments(
                    T_Executor const& worker,
                    T_ElectronDataBox const electronDataBox,
                    acclib::NdVector<spatialDims> const tilecellIdx)
                {
                    auto sums = MomentSums{scalar_64{0.0}, vec3_64::create(0.0), vec3_64::create(0.0)};

                    auto particleLoop
                        = acclib::particles::algorithm::acc::makeIndexSweep(worker, electronDataBox, tilecellIdx);

                    particleLoop(
                        [&sums](auto const&, auto& particle)
                        {
                            auto const weighting = scalar_64{particle[weighting_]};
                            sums.weighting += weighting;
                            auto const perWeightMomentum
                                = precisionConvert<scalar_64>(particle[momentum_]) / weighting;
                            sums.momentum += weighting * perWeightMomentum;
                            sums.momentumSq += weighting * perWeightMomentum * perWeightMomentum;
                        });
                    return sums;
                }

                template<typename T_Executor>
                DEVICE_INLINE static void addToTileCell(
                    T_Executor const& worker,
                    MomentSums const& laneSums,
                    scalar_64& tilecellAccumWeighting,
                    vec3_64& tilecellAccumMomentum,
                    vec3_64& tilecellAccumMomentumSq)
                {
                    alpaka::atomicAdd(
                        worker.getAccelerator(),
                        &tilecellAccumWeighting,
                        laneSums.weighting,
                        ::alpaka::hierarchy::Threads{});
                    for(uint32_t d = 0; d < 3; d++)
                        alpaka::atomicAdd(
                            worker.getAccelerator(),
                            &(tilecellAccumMomentum[d]),
                            laneSums.momentum[d],
                            ::alpaka::hierarchy::Threads{});
                    for(uint32_t d = 0; d < 3; d++)
                        alpaka::atomicAdd(
                            worker.getAccelerator(),
                            &(tilecellAccumMomentumSq[d]),
                            laneSums.momentumSq[d],
                            ::alpaka::hierarchy::Threads{});
                }

                template<typename T_Executor, typename T_ElectronDataBox, typename T_ResultDataBox>
                DEVICE_INLINE void check(
                    T_Executor const& worker,
                    acclib::NdVector<spatialDims> const tilecellIdx,
                    TileCellMoments const& moments,
                    T_ElectronDataBox const electronDataBox,
                    T_ResultDataBox resultDataBox) const
                {
                    auto const cellExtent = sim.scaledUnits.getCellExtent();
                    auto const tilecellVolume
                        = cellExtent.componentProduct()
                          * precisionConvert<scalar_64>(TileCellSize::toRuntimeVector().componentProduct());
                    auto const weightedDensity = moments.accumWeighting / tilecellVolume;

                    using ParticleBatch = typename T_ElectronDataBox::PageType;
                    auto const mass = static_cast<double>(plasmasim::traits::frame::particleMassOf<ParticleBatch>());
                    auto const kT = (moments.momentumSpread[0] + moments.momentumSpread[1] + moments.momentumSpread[2]) / (3.0 * mass);
                    auto const tempInKeV = kT * sim.unit.energyScale() / sim.si.conv().electronVoltToJoule(1.0e3);
                    auto const speciesCharge = plasmasim::traits::frame::weightedCharge<ParticleBatch>();
                    auto const debyeScreening
                        = sqrt(sim.scaledUnits.getPermittivity() * kT / (weightedDensity * speciesCharge * speciesCharge));
                    auto largestCellEdge = cellExtent[0];
                    for(uint32_t d = 1; d < spatialDims; d++)
                        largestCellEdge = math::max(largestCellEdge, cellExtent[d]);
                    bool const isDebyeSubCell = (debyeScreening < largestCellEdge);

                    auto& estimate = resultDataBox(0);
                    addToEstimate(worker, &estimate.numUsedTileCells, 1u);
                    if(isDebyeSubCell)
                        addToEstimate(worker, &estimate.numFailingTileCells, 1u);
                    addToEstimate(worker, &estimate.accumWeighting, moments.accumWeighting);
                    addToEstimate(worker, &estimate.accumTempKeV, moments.accumWeighting * tempInKeV);
                    addToEstimate(worker, &estimate.accumDebyeLength, moments.accumWeighting * debyeScreening);
                }

                template<typename T_Executor, typename T_Value>
                DEVICE_INLINE static void addToEstimate(T_Executor const& worker, T_Value* const field, T_Value const& value)
                {
                    alpaka::atomicAdd(worker.getAccelerator(), field, value, ::alpaka::hierarchy::Blocks{});
                }
            };

        }
    }
}
