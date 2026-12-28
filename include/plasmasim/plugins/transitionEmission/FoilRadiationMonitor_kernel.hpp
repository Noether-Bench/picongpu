
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/transitionRadiation_param.hpp"
#include "plasmasim/plugins/farFieldEmission/emissionFormFactor.hpp"
#include "plasmasim/plugins/transitionEmission/TransitionEvaluator.hpp"
#include "plasmasim/plugins/transitionEmission/TransitionMask.hpp"
#include "plasmasim/plugins/transitionEmission/KinematicSnapshot.hpp"
#include "plasmasim/plugins/transitionEmission/freqGrids/EvenlySpacedFrequencies.hpp"
#include "plasmasim/plugins/transitionEmission/freqGrids/ExplicitFrequencies.hpp"
#include "plasmasim/plugins/transitionEmission/freqGrids/LogSpacedFrequencies.hpp"
#include "plasmasim/dimless/transitionRadiation_scaled.hpp"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam/IndexSweep.hpp>
#include <acclib/memory/shared/Allocate.hpp>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {

            struct KernelFoilRadiationParticles
            {
                template<typename T_ParticleRef>
                DEVICE_INLINE static vec3_X locationRelativeToFoil(
                    T_ParticleRef par,
                    NdVector<spatialDims> const& tileGlobalOffset,
                    scalar_X const foilLocationY)
                {
                    int const tileCellCoord = par[cellInTile_];

                    vecD_X const pos = par[position_];

                    NdVector<spatialDims> const globalPos
                        = tileGlobalOffset + acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), tileCellCoord);

                    vec3_X domainLocation;
                    domainLocation[2] = 0.0;
                    for(uint32_t i = 0; i < spatialDims; ++i)
                        domainLocation[i] = (scalar_X(globalPos[i]) + pos[i]) * sim.scaledUnits.getCellExtent()[i];

                    domainLocation[1] -= foilLocationY;
                    return domainLocation;
                }

                template<
                    typename T_PtclBox,
                    typename T_DeviceBox,
                    typename T_ComplexDataBox,
                    typename T_Tiling,
                    typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_PtclBox pb,
                    NdVector<spatialDims> globalOrigin,
                    T_Tiling tiler,
                    NdVector<spatialDims> domainExtent,
                    scalar_X foilLocationY,
                    transitionEmission::freqGrids::FrequencyFunctor frequencyFunctor,
                    T_DeviceBox incoherentFoilRadiation,
                    T_DeviceBox numPtcls,
                    T_ComplexDataBox cohFoilRadiationPara,
                    T_ComplexDataBox cohFoilRadiationPerp) const
                {
                    using phasor_X = alpaka::Complex<scalar_X>;
                    using complex_double = alpaka::Complex<scalar_64>;

                    constexpr uint32_t pageCapacity = T_PtclBox::pageCapacity;

                    using PageType = typename T_PtclBox::PageType;
                    using PagePtr = typename T_PtclBox::PagePtr;


                    ACCLIB_SMEM(worker, energyPerpendicular_s, memory::Array<scalar_X, pageCapacity>);

                    ACCLIB_SMEM(worker, energyParallel_s, memory::Array<scalar_X, pageCapacity>);

                    ACCLIB_SMEM(worker, formFactorArgument_s, memory::Array<phasor_X, pageCapacity>);

                    ACCLIB_SMEM(worker, emissionWeight_s, memory::Array<scalar_X, pageCapacity>);

                    ACCLIB_SMEM(worker, savedCount_s, int);

                    int const angle_index = worker.blockDomainIndexND().x();

                    vec3_X const look = transitionEmission::detectorDirection(angle_index);

                    NdVector<spatialDims> const guardingTileCells = tiler.getGuardingTileCells();

                    NdVector<spatialDims> const tileCellCount(tiler.getGridTileCells() - 2 * guardingTileCells);

                    int const numTiles = tileCellCount.componentProduct();

                    auto const accumulateFrequency = [&](uint32_t const o)
                    {
                        scalar_X incoherentSum = 0.0;
                        scalar_X weightTotal = 0.0;
                        for(int j = 0; j < savedCount_s; ++j)
                        {
                            incoherentSum
                                += emissionWeight_s[j]
                                   * (energyPerpendicular_s[j] * energyPerpendicular_s[j] + energyParallel_s[j] * energyParallel_s[j]);
                            weightTotal += emissionWeight_s[j];
                        }

                        scalar_X const angFreq = frequencyFunctor(o);
                        gaussSphereFormModel::CoherentFormFactor const gaussSphereFormModel{
                            angFreq,
                            precisionConvert<scalar_64>(look)};

                        phasor_X cohSumPara = phasor_X(0.0, 0.0);
                        phasor_X cohSumPerp = phasor_X(0.0, 0.0);
                        for(int j = 0; j < savedCount_s; ++j)
                        {
                            phasor_X const spectralWeight
                                = transitionEmission::calcTransitionFactor(formFactorArgument_s[j], angFreq)
                                  * gaussSphereFormModel(emissionWeight_s[j]);

                            cohSumPara += energyParallel_s[j] * spectralWeight;
                            cohSumPerp += energyPerpendicular_s[j] * spectralWeight;
                        }

                        uint32_t const index
                            = static_cast<uint32_t>(angle_index) * transitionEmission::freqGrids::numFreqSamples + o;
                        incoherentFoilRadiation[index] += incoherentSum;
                        numPtcls[index] += weightTotal;
                        cohFoilRadiationPara[index] += cohSumPara;
                        cohFoilRadiationPerp[index] += cohSumPerp;
                    };


                    for(int tileCellIndex = 0; tileCellIndex <= numTiles; ++tileCellIndex)
                    {
                        NdVector<spatialDims> const tileCell
                            = acclib::math::linearToNdCoords(tileCellCount, tileCellIndex) + guardingTileCells;


                        NdVector<spatialDims> const tileGlobalOffset(
                            globalOrigin + ((tileCell - guardingTileCells) * TileCellSize::toRuntimeVector()));

                        PagePtr frame = pb.getLastPage(tileCell);

                        cellLocalId_t particlesInPage = pb.getTileCell(tileCell).getSizeLastPage();

                        while(frame.isValid())
                        {
                            worker.sync();

                            auto onlyLeader = workerTeam::makeLeader(worker);

                            onlyLeader([&]() { savedCount_s = 0; });

                            worker.sync();

                            auto particleLoop = workerTeam::makeIndexSweep<pageCapacity>(worker);

                            particleLoop(
                                [&](uint32_t const linearIdx)
                                {
                                    if(linearIdx < particlesInPage)
                                    {
                                        auto par = frame[linearIdx];
                                        vec3_X const particleMomentumVector = par[momentum_];

                                        int particleSlot = -1;

                                        if((particleMomentumVector * particleMomentumVector).componentSum() > 0.0)
                                        {
                                            if(transitionEmission::getTransitionEmissionMask(par))
                                                particleSlot = kernel::concurrentIncrement(
                                                    worker,
                                                    &savedCount_s,
                                                    ::alpaka::hierarchy::Threads{});

                                            if(particleSlot != -1)
                                            {
                                                vec3_X const domainLocation
                                                    = locationRelativeToFoil(par, tileGlobalOffset, foilLocationY);
                                                scalar_X const weighting = par[weighting_];
                                                emissionWeight_s[particleSlot] = weighting;

                                                scalar_X const speciesRestMass
                                                    = plasmasim::traits::attribute::particleMassOf(weighting, par);

                                                transitionEmission::KinematicSnapshot particle(
                                                    domainLocation,
                                                    particleMomentumVector,
                                                    speciesRestMass);

                                                transitionEmission::TransitionEvaluator const emissionCalculator
                                                    = transitionEmission::TransitionEvaluator(particle, look);

                                                energyParallel_s[particleSlot] = emissionCalculator.calcParallelEnergy();

                                                energyPerpendicular_s[particleSlot] = emissionCalculator.calcPerpendicularEnergy();

                                                formFactorArgument_s[particleSlot]
                                                    = emissionCalculator.calcTransitionExponent();
                                            }
                                        }
                                    }
                                });
                            worker.sync();

                            for(uint32_t o = worker.workerOrdinal(); o < transitionEmission::freqGrids::numFreqSamples;
                                o += T_Executor::numWorkers())
                                accumulateFrequency(o);

                            worker.sync();

                            particlesInPage = pageCapacity;
                            frame = pb.getPreviousPage(frame);
                        }
                    }
                }
            };

        }
    }
}
