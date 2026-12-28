
#pragma once

#include "plasmasim/algorithms/Set.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/SpaceMomentumHist/RangePair.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"

#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/kernel/operation/Atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>

#include <utility>

namespace plasmasim
{
    namespace spaceMomentum
    {
        struct MomentumBinning
        {
            uint32_t component;
            RangePair<scalar_X, scalar_X> bounds;
        };
    }

    template<uint32_t spatial_dir, uint32_t num_momentum_bins>
    struct ParticleHistogramFunctor
    {
        typedef void result_type;

        HOST_DEVICE_INLINE static uint32_t spatialBinOf(int const flatCellIdx)
        {
            acclib::math::UInt32<spatialDims> const tileCellCoord(acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), flatCellIdx));
            return tileCellCoord[spatial_dir];
        }

        HOST_DEVICE_INLINE static int momentumBinOf(
            scalar_X const momentumValue,
            scalar_X const weighting,
            spaceMomentum::RangePair<scalar_X, scalar_X> const& momentum_bounds)
        {
            scalar_X const bounds_fraction
                = (momentumValue / weighting - momentum_bounds.first) / (momentum_bounds.second - momentum_bounds.first);
            int momentum_bin = int(bounds_fraction * scalar_X(num_momentum_bins));

            if(momentum_bin < 0)
                momentum_bin = 0;
            if(momentum_bin >= static_cast<int32_t>(num_momentum_bins))
                momentum_bin = num_momentum_bins - 1;
            return momentum_bin;
        }

        template<typename T_ParticleRef, typename T_SharedHistogram, typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_ParticleRef particle,
            T_SharedHistogram sharedHistogram,
            spaceMomentum::MomentumBinning const& binning)
        {
            using float_Hist = typename T_SharedHistogram::ValueType;

            scalar_X const weighting = particle[weighting_];
            scalar_X const charge = plasmasim::traits::attribute::weightedCharge(weighting, particle);
            float_Hist const cellChargeDensity
                = precisionConvert<float_Hist>(charge / sim.scaledUnits.getCellExtent().componentProduct());

            uint32_t const spatial_bin = spatialBinOf(particle[cellInTile_]);
            int const momentum_bin = momentumBinOf(particle[momentum_][binning.component], weighting, binning.bounds);

            alpaka::atomicAdd(
                worker.getAccelerator(),
                &(sharedHistogram(NdVector<2>(momentum_bin, spatial_bin))),
                cellChargeDensity,
                ::alpaka::hierarchy::Threads{});
        }
    };

    template<typename Species, typename float_Hist, uint32_t num_momentum_bins, uint32_t spatial_dir, typename T_Predicate>
    struct BlockHistogramFunctor
    {
        typedef void result_type;

        typedef typename Species::ParticleSpeciesBoxType TSpeciesBox;

        TSpeciesBox speciesBox;
        acclib::DataAccessor<PitchedAccessor<float_Hist, 2>> accumHistogram;
        uint32_t momentum_elem;
        spaceMomentum::RangePair<scalar_X, scalar_X> momentum_bounds;
        T_Predicate particleSelector;

        HOST_DEVICE_INLINE
        BlockHistogramFunctor(
            TSpeciesBox const& pb,
            acclib::DataAccessor<PitchedAccessor<float_Hist, 2>> histogramBox,
            uint32_t const momentum_dir,
            spaceMomentum::RangePair<scalar_X, scalar_X> const& momentum_limits,
            T_Predicate const& ptclFilter)
            : speciesBox(pb)
            , accumHistogram(histogramBox)
            , momentum_elem(momentum_dir)
            , momentum_bounds(momentum_limits)
            , particleSelector(ptclFilter)
        {
        }

        HOST_DEVICE_INLINE BlockHistogramFunctor(BlockHistogramFunctor const&) = default;

        HOST_DEVICE_INLINE BlockHistogramFunctor& operator=(BlockHistogramFunctor const&) = default;

        template<typename T_Executor, typename T_Tiling>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_Tiling const& tiler) const
        {
            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            auto const localTileIdx = linearTileIdx - tiler.getGuardingTileCells();

            constexpr int cellsAlongDir = TileCellSize::template at<spatial_dir>::type::value;
            using SharedHistLayout = TileDescription<acclib::math::CT::Int<num_momentum_bins, cellsAlongDir>>;
            auto sharedHistogram = acclib::CachedAccessor::create<0u, float_Hist>(worker, SharedHistLayout{});

            Set<float_Hist> set(float_Hist{0.0});
            auto sharedHistCollective = makeLockstepCellLoop<SharedHistLayout>();

            auto const binParticles = [&]()
            {
                ParticleHistogramFunctor<spatial_dir, num_momentum_bins> particleHistogramFunctor;

                auto accSelector = particleSelector(worker, localTileIdx);

                auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(
                    worker,
                    speciesBox,
                    NdVector<spatialDims>(linearTileIdx));

                spaceMomentum::MomentumBinning const binning{momentum_elem, momentum_bounds};
                particleLoop(
                    [&](auto const& laneExecutor, auto& particle)
                    {
                        if(accSelector(laneExecutor, particle))
                            particleHistogramFunctor(laneExecutor, particle, sharedHistogram, binning);
                    });
            };

            auto const addToGlobalHistogram = [&]()
            {
                auto tilecellOffset = localTileIdx * TileCellSize::toRuntimeVector();
                auto const atomicOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Blocks>{};
                sharedHistCollective(
                    worker,
                    atomicOp,
                    accumHistogram.shift({0, tilecellOffset[spatial_dir]}),
                    sharedHistogram);
            };

            sharedHistCollective(worker, set, sharedHistogram);
            worker.sync();

            binParticles();
            worker.sync();

            addToGlobalHistogram();
        }
    };

}
