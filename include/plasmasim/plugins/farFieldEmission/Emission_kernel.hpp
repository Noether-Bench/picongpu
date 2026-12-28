

#pragma once


#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/fieldAmplitude.hpp"
#include "plasmasim/plugins/farFieldEmission/particle_field_calc.hpp"
#include "plasmasim/plugins/farFieldEmission/validate_configuration.hpp"
#include "plasmasim/plugins/farFieldEmission/freqGrids/emission_uniform_frequency.hpp"
#include "plasmasim/plugins/farFieldEmission/freqGrids/emission_tabulated_frequency.hpp"
#include "plasmasim/plugins/farFieldEmission/freqGrids/emission_log_frequency.hpp"
#include "plasmasim/plugins/farFieldEmission/getEmissionMask.hpp"
#include "plasmasim/plugins/farFieldEmission/nyquist_cutoff.hpp"
#include "plasmasim/plugins/farFieldEmission/particle.hpp"
#include "plasmasim/plugins/farFieldEmission/emissionFormFactor.hpp"
#include "plasmasim/plugins/farFieldEmission/spatialWeights.hpp"
#include "plasmasim/traits/frame/ChargeTrait.hpp"
#include "sys/stat.h"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/memory/Array.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            struct RetardedTimeFunctor
            {
            private:
                HOST_DEVICE_INLINE static auto lightTravelTime(vector_double const& r, vector_double const& n)
                {
                    return (n * r) / (plasmasim::sim.scaledUnits.getLightVelocity());
                }

            public:
                HOST_DEVICE_INLINE plasmasim::scalar_64 operator()(
                    KinematicSnapshot const& particle,
                    vector_double const& n,
                    plasmasim::scalar_64 const t) const
                {
                    return static_cast<plasmasim::scalar_64>(t - lightTravelTime(particle.getPositionAt<When::now>(), n));
                }
            };

            struct EmissionTiming
            {
                plasmasim::scalar_64 stepSize;
                plasmasim::scalar_64 simTime;
            };

            template<typename TimeEvaluator, typename VectorEvaluator>
            class ParticleFieldCalc
            {
            public:
                HOST_DEVICE_INLINE ParticleFieldCalc(KinematicSnapshot const& particle, EmissionTiming const& timing)
                    : m_snapshot(particle)
                    , m_timing(timing)
                {
                }

                HOST_DEVICE_INLINE vector_double getFieldVector(vector_double const& n) const
                {
                    vector_double const view_direction(n.normalizedDirection());
                    return evaluateAlong<VectorEvaluator>(view_direction, m_timing.stepSize);
                }

                HOST_DEVICE_INLINE plasmasim::scalar_64 getRetardedTime(vector_double const view_direction) const
                {
                    return evaluateAlong<TimeEvaluator>(view_direction, m_timing.simTime);
                }

            private:
                template<typename Evaluator>
                HOST_DEVICE_INLINE auto evaluateAlong(vector_double const& view_direction, plasmasim::scalar_64 const time) const
                {
                    Evaluator const evaluator;
                    return evaluator(m_snapshot, view_direction, time);
                }

                KinematicSnapshot const& m_snapshot;
                EmissionTiming const m_timing;
            };

            struct ParticleRadiationKernel
            {
                template<typename PtclBox, typename OutputBox, typename Mapping, typename T_Executor>
                DEVICE_INLINE
                    void
                    operator()(
                        T_Executor const& worker,
                        PtclBox pb,
                        OutputBox farFieldEmission,
                        NdVector<spatialDims> globalOrigin,
                        uint32_t currentStep,
                        Mapping tiler,
                        emission_sampling::FrequencyFunctor frequencyFunctor,
                        NdVector<spatialDims> domainExtent) const
                {
                    namespace po = boost::program_options;
                    using ComplexFieldSum = plasmasim::plugins::farFieldEmission::ComplexFieldSum<>;
                    constexpr uint32_t pageCapacity = PtclBox::pageCapacity;

                    using PageType = typename PtclBox::PageType;
                    using PagePtr = typename PtclBox::PagePtr;

                    using namespace parameters;


                    ACCLIB_SMEM(worker, amplitudeVectors_s, memory::Array<vector_double, pageCapacity>);

                    ACCLIB_SMEM(worker, retardedTime_s, memory::Array<plasmasim::scalar_X, pageCapacity>);

                    ACCLIB_SMEM(worker, emissionWeight_s, memory::Array<scalar_X, pageCapacity>);

                    ACCLIB_SMEM(worker, savedCount_s, int);

                    ACCLIB_SMEM(worker, nyquistFilter_s, memory::Array<NyquistCutoff, pageCapacity>);

                    int const angle_index = worker.blockDomainIndexND().x();

                    plasmasim::scalar_64 const t(plasmasim::scalar_64(currentStep) * plasmasim::scalar_64(sim.scaledUnits.getStepSize()));

                    vector_double const look = radiation_detector::detectorDirection(angle_index);

                    NdVector<spatialDims> const guardingTileCells = tiler.getGuardingTileCells();

                    NdVector<spatialDims> const tileCellCount(tiler.getGridTileCells() - 2 * guardingTileCells);

                    int const numTiles = tileCellCount.componentProduct();

                    auto const tileCellExtent = TileCellSize::toRuntimeVector();

                    scalar_X const particle_electric_charge = traits::frame::weightedCharge<PageType>();

                    auto const spectrumOffset = angle_index * emission_sampling::num_freq_samples;

                    int const jobCount = worker.gridDomainSizeND().y();
                    int const jobIndex = worker.blockDomainIndexND().y();

                    auto const storeParticleSample = [&](auto& par,
                                                         int const particleSlot,
                                                         NdVector<spatialDims> const& tileGlobalOffset,
                                                         vector_default const& particle_impulse_prev,
                                                         vector_default const& particle_impulse_now)
                    {
                        int const tileCellCoord = par[cellInTile_];

                        vecD_X const pos = par[position_];

                        NdVector<spatialDims> const globalPos
                            = tileGlobalOffset
                              + acclib::math::linearToNdCoords(tileCellExtent, tileCellCoord);

                        emissionTaper::SpatialWindowFunction const windowFunctor;

                        scalar_X windowWeight = 1.0;

                        vector_double particle_position_now;
                        particle_position_now[2] = 0.0;
                        for(uint32_t d = 0; d < spatialDims; ++d)
                        {
                            particle_position_now[d]
                                = (scalar_64(globalPos[d]) + pos[d]) * sim.scaledUnits.getCellExtent()[d];
                            windowWeight *= windowFunctor(
                                particle_position_now[d],
                                domainExtent[d] * sim.scaledUnits.getCellExtent()[d]);
                        }

                        scalar_X const weighting = par[weighting_];

                        emissionWeight_s[particleSlot] = weighting;

                        scalar_X const particle_rest_mass
                            = plasmasim::traits::attribute::particleMassOf(weighting, par);


                        KinematicSnapshot const particle(
                            particle_position_now,
                            particle_impulse_prev,
                            particle_impulse_now,
                            particle_rest_mass);

                        using EmissionCalcTypeOne = ParticleFieldCalc<RetardedTimeFunctor, SquaredDirectSum>;

                        EmissionCalcTypeOne const emissionCalc(particle, EmissionTiming{sim.scaledUnits.getStepSize(), t});

                        amplitudeVectors_s[particleSlot]
                            = emissionCalc.getFieldVector(look) * particle_electric_charge
                              * plasmasim::scalar_64(sim.scaledUnits.getStepSize());

                        retardedTime_s[particleSlot]
                            = static_cast<scalar_X>(emissionCalc.getRetardedTime(look));

                        nyquistFilter_s[particleSlot] = NyquistCutoff(look, particle);

                        amplitudeVectors_s[particleSlot] *= windowWeight;
                    };

                    auto const accumulateSpectrum = [&](uint32_t const o)
                    {
                        ComplexFieldSum fieldAmplitude = ComplexFieldSum::zero();

                        plasmasim::scalar_X const angFreq = static_cast<scalar_X>(frequencyFunctor(o));

                        emissionFormFactor::CoherentFormFactor const localFormFactor{angFreq, look};

                        for(int j = 0; j < savedCount_s; ++j)
                        {
                            if(nyquistFilter_s[j].check(angFreq))
                            {
                                scalar_X const formFactorSample = localFormFactor(emissionWeight_s[j]);
                                scalar_X const phase = retardedTime_s[j] * angFreq;
                                fieldAmplitude.accumulateParticleTerm(amplitudeVectors_s[j], phase, formFactorSample);
                            }
                        }

                        farFieldEmission(NdVector<2>(spectrumOffset + o, jobIndex))
                            += fieldAmplitude;
                    };

                    for(int tile_cell_index = jobIndex; tile_cell_index < numTiles; tile_cell_index += jobCount)
                    {
                        NdVector<spatialDims> const linearTileIdx
                            = acclib::math::linearToNdCoords(tileCellCount, tile_cell_index) + guardingTileCells;

                        NdVector<spatialDims> const tileGlobalOffset(
                            globalOrigin + ((linearTileIdx - guardingTileCells) * tileCellExtent));

                        namespace accAlgorithms = acclib::particles::algorithm::acc;
                        auto forEachPageInTileCell
                            = accAlgorithms::makeVisitPage<accAlgorithms::Forward>(worker, pb, linearTileIdx);

                        if(!forEachPageInTileCell.hasPtcls())
                            continue;

                        forEachPageInTileCell(
                            [&](auto const& laneExecutor, auto& pageLane)
                            {
                                workerTeam::makeLeader(worker)([&]() { savedCount_s = 0; });

                                worker.sync();

                                auto forEachParticleInPage = forEachPageInTileCell.lockstepVisit();

                                forEachParticleInPage(
                                    [&](uint32_t const linearIdx, auto& frame)
                                    {
                                        auto par = frame[linearIdx % pageCapacity];
                                        if(par[multiplicityTag_] != 1)
                                            return;

                                        vector_default const particle_impulse_now = vector_default(par[momentum_]);
                                        vector_default const particle_impulse_prev = vector_default(par[momentumPrevious_]);
                                        int particleSlot = -1;

                                        if(particle_impulse_now != particle_impulse_prev)
                                        {
                                            if(getEmissionMask(par))
                                                particleSlot = kernel::concurrentIncrement(
                                                    worker,
                                                    &savedCount_s,
                                                    ::alpaka::hierarchy::Threads{});


                                            if(particleSlot != -1)
                                                storeParticleSample(par, particleSlot, tileGlobalOffset, particle_impulse_prev, particle_impulse_now);
                                        }
                                    },
                                    pageLane);

                                worker.sync();

                                auto forEachSpectrum = workerTeam::makeIndexSweep<emission_sampling::num_freq_samples>(worker);
                                forEachSpectrum(accumulateSpectrum);

                                worker.sync();
                            });
                    }
                }
            };

        }
    }
}
