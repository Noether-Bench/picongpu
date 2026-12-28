
#pragma once

#include "FieldScratch.hpp"
#include "plasmasim/algorithms/Set.hpp"
#include "plasmasim/defines.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/particles/page_types.hpp>
#include <acclib/particles/views/StoreView.hpp>

namespace plasmasim
{
    using namespace acclib;

    template<typename T_CacheBlockLayout>
    struct KernelComputeTileCells
    {
        template<
            typename T_ScratchBox,
            typename T_PtclBox,
            typename T_PageSolver,
            typename T_Tiling,
            typename T_Executor,
            typename T_ParticlePredicate>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_Tiling tiler,
            T_PtclBox boxPtcl,
            T_ParticlePredicate particleSelector,
            T_PageSolver pageSolver,
            T_ScratchBox fieldScratch) const
        {
            using PagePtr = typename T_PtclBox::PagePtr;
            using TileCellSize = typename T_CacheBlockLayout::TileCellSize;

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            auto accSelector = particleSelector(worker, linearTileIdx - tiler.getGuardingTileCells());

            namespace accAlgorithms = acclib::particles::algorithm::acc;
            auto particleLoop
                = accAlgorithms::makeIndexSweep<accAlgorithms::Forward>(worker, boxPtcl, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            auto cachedAccumulator = CachedAccessor::create<0, typename T_ScratchBox::ValueType>(worker, T_CacheBlockLayout{});
            auto collective = makeLockstepCellLoop<T_CacheBlockLayout>();

            clearTileCache<typename T_ScratchBox::ValueType>(worker, collective, cachedAccumulator);
            depositTileParticles<TileCellSize>(worker, particleLoop, pageSolver, accSelector, cachedAccumulator);
            flushTileCache<TileCellSize>(worker, collective, fieldScratch, linearTileIdx, cachedAccumulator);
        }

        template<typename T_Value, typename T_Executor, typename T_CellLoop, typename T_Cache>
        DEVICE_INLINE static void clearTileCache(T_Executor const& worker, T_CellLoop& collective, T_Cache& tileCache)
        {
            Set<T_Value> set(scalar_X(0.0));
            collective(worker, set, tileCache);

            worker.sync();
        }

        template<
            typename T_TileCellSize,
            typename T_Executor,
            typename T_ParticleLoop,
            typename T_PageSolver,
            typename T_Selector,
            typename T_Cache>
        DEVICE_INLINE static void depositTileParticles(
            T_Executor const& worker,
            T_ParticleLoop& particleLoop,
            T_PageSolver& pageSolver,
            T_Selector& accSelector,
            T_Cache& tileCache)
        {
            particleLoop([&accSelector, &tileCache, &pageSolver](auto const& laneExecutor, auto& particle)
                         { pageSolver(laneExecutor, particle, T_TileCellSize::toRuntimeVector(), accSelector, tileCache); });

            worker.sync();
        }

        template<typename T_TileCellSize, typename T_Executor, typename T_CellLoop, typename T_ScratchBox, typename T_Cache>
        DEVICE_INLINE static void flushTileCache(
            T_Executor const& worker,
            T_CellLoop& collective,
            T_ScratchBox fieldScratch,
            NdVector<spatialDims> const& tileIdx,
            T_Cache& tileCache)
        {
            acclib::math::operation::Add add;
            NdVector<spatialDims> const tileOriginOffset = tileIdx * T_TileCellSize::toRuntimeVector();
            auto fieldScratchBlock = fieldScratch.shift(tileOriginOffset);
            collective(worker, add, fieldScratchBlock, tileCache);
        }
    };

    template<typename T_ModifierOperation, typename T_TileSize>
    struct ApplyModifierKernel
    {
        template<typename T_Executor, typename T_Tiler, typename T_DstBox, typename T_ModifierBox>
        DEVICE_INLINE void operator()(T_Executor const& worker, T_Tiler const tiler, T_DstBox box1, T_ModifierBox const& box2) const
        {
            NdVector<spatialDims> const block(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            NdVector<spatialDims> const blockOriginCell = block * T_TileSize::toRuntimeVector();
            auto dstBlock = box1.shift(blockOriginCell);
            auto srcBlock = box2.shift(blockOriginCell);

            using BlockRegionConfiguration = acclib::TileDescription<T_TileSize>;
            auto blockApplier = makeLockstepCellLoop<BlockRegionConfiguration>();
            T_ModifierOperation pairwiseOp;
            blockApplier(worker, pairwiseOp, dstBlock, srcBlock);
        }
    };

}
