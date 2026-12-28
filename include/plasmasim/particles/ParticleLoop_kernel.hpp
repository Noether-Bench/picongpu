
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/particles/GatherForPusher.hpp"
#include "plasmasim/particles/RelocateParticle.hpp"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/particles/page_types.hpp>
#include <acclib/particles/views/StoreView.hpp>
#include <acclib/particles/views/SliceView.hpp>
#include <acclib/particles/operations/Assign.hpp>
#include <acclib/particles/operations/DropAttributes.hpp>
#include <acclib/traits/FlagPresence.hpp>

namespace plasmasim
{
    struct ParticleTransferKernel
    {
        template<
            typename T_DestPtclBox,
            typename T_SrcPtclBox,
            typename T_TransformFunctor,
            typename T_SrcPredicate,
            typename T_Tiling,
            typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_DestPtclBox outBox,
            T_SrcPtclBox inputParticleBox,
            T_TransformFunctor transformFunctor,
            T_SrcPredicate srcSelectFunctor,
            IdCounter idCounter,
            T_Tiling const tiler) const
        {
            using namespace acclib::particles::operations;

            using DestPagePtr = typename T_DestPtclBox::PagePtr;
            using SrcPagePtr = typename T_SrcPtclBox::PagePtr;

            constexpr uint32_t pageCapacity = T_SrcPtclBox::pageCapacity;

            ACCLIB_SMEM(worker, srcPage, SrcPagePtr);
            ACCLIB_SMEM(worker, destPage, DestPagePtr);

            NdVector<spatialDims> const linearTileIdx = tiler.getTileCellIndex(worker.blockDomainIndexND());

            NdVector<spatialDims> const localTileOffset = linearTileIdx - tiler.getGuardingTileCells();

            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader(
                [&]()
                {
                    srcPage = inputParticleBox.getFirstPage(linearTileIdx);
                    if(srcPage.isValid())
                    {
                        destPage = outBox.getEmptyPage(worker);
                    }
                });

            auto workerManipulator = transformFunctor(worker, localTileOffset);
            auto workerSrcPredicate = srcSelectFunctor(worker, localTileOffset);

            worker.sync();

            while(srcPage.isValid())
            {
                workerTeam::makeIndexSweep<pageCapacity>(worker)(
                    [&](uint32_t const linearIdx)
                    {
                        auto ptclDest = destPage[linearIdx];
                        auto ptclSrc = srcPage[linearIdx];
                        if(ptclSrc[multiplicityTag_] != 1)
                            ptclSrc.clearHandle();

                        if(workerSrcPredicate(worker, ptclSrc))
                        {
                            ptclDest.derive(worker, idCounter, ptclSrc);

                            workerManipulator(worker, ptclDest, ptclSrc);
                        }
                    });

                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        outBox.setAsLastPage(worker, destPage, linearTileIdx);

                        srcPage = inputParticleBox.getNextPage(srcPage);
                        if(srcPage.isValid())
                        {
                            destPage = outBox.getEmptyPage(worker);
                        }
                    });
                worker.sync();
            }
        }
    };

    template<typename T_DataRegion>
    struct ParticleAdvanceFlagKernel
    {
        template<
            typename T_PtclBox,
            typename T_ElectricBox,
            typename T_MagneticBox,
            typename T_ParticleVisitor,
            typename T_Tiling,
            typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_PtclBox pb,
            T_ElectricBox electricField,
            T_MagneticBox magneticField,
            uint32_t const currentStep,
            T_ParticleVisitor particleVisitor,
            T_Tiling tiler) const
        {
            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            NdVector<spatialDims> const tileGlobalOffset = linearTileIdx * TileCellSize::toRuntimeVector();

            int particleExitFlag = 0;

            ACCLIB_SMEM(worker, tileCellShiftNeeded, int);

            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader([&]() { tileCellShiftNeeded = 0; });

            auto cachedMagneticBox = CachedAccessor::create<0, typename T_MagneticBox::ValueType>(worker, T_DataRegion());
            auto cachedElectricBox = CachedAccessor::create<1, typename T_ElectricBox::ValueType>(worker, T_DataRegion());

            worker.sync();

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, pb, linearTileIdx);

            if(!particleLoop.hasPtcls())
                return;

            copyToCache(worker, cachedMagneticBox, magneticField.shift(tileGlobalOffset));
            copyToCache(worker, cachedElectricBox, electricField.shift(tileGlobalOffset));

            worker.sync();

            particleLoop(
                [&cachedElectricBox, &cachedMagneticBox, currentStep, &particleExitFlag, &particleVisitor](
                    auto const& laneExecutor,
                    auto& particle)
                { particleVisitor(laneExecutor, particle, cachedElectricBox, cachedMagneticBox, currentStep, particleExitFlag); });

            worker.sync();

            if(particleExitFlag == 1 && tileCellShiftNeeded == 0)
            {
                kernel::concurrentExchange(worker, &tileCellShiftNeeded, 1, ::alpaka::hierarchy::Threads{});
            }

            worker.sync();

            onlyLeader(
                [&]()
                {
                    if(tileCellShiftNeeded == 1)
                    {
                        pb.getTileCell(linearTileIdx).markForShift();
                    }
                });
        }

    private:
        template<typename T_Executor, typename T_Cache, typename T_FieldView>
        DEVICE_INLINE static void copyToCache(T_Executor const& worker, T_Cache& cache, T_FieldView fieldView)
        {
            acclib::math::operation::Assign assign;
            makeLockstepCellLoop<T_DataRegion>()(worker, assign, cache, fieldView);
        }
    };

    template<class MotionIntegrator, class TVec, class T_FieldGatherScheme>
    struct AdvanceParticlesPerPage
    {
        template<typename T_Executor, typename T_ParticleRef, class ElectricBox, class MagneticBox>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_ParticleRef& particle,
            ElectricBox& electricBox,
            MagneticBox& magneticBox,
            uint32_t const currentStep,
            int& particleExitFlag) const
        {
            vecD_X pos = particle[position_];
            int const cellInTileIdx = particle[cellInTile_];

            NdVector<TVec::dim> particleCellCoord = acclib::math::linearToNdCoords(TVec::toRuntimeVector(), cellInTileIdx);

            auto electricInterpolator = gatherAround<ElectricField>(electricBox, particleCellCoord);
            auto magneticInterpolator = gatherAround<MagneticField>(magneticBox, particleCellCoord);

            MotionIntegrator push;
            push(magneticInterpolator, electricInterpolator, particle, pos, currentStep);

            bool const crossedTileBorder = particles::relocateParticle(particle, pos);
            if(crossedTileBorder)
                particleExitFlag = 1;
        }

    private:
        template<typename T_GatherField, typename T_Box>
        DEVICE_INLINE static auto gatherAround(T_Box& gatheredBox, NdVector<TVec::dim> const& cellCoord)
        {
            traits::FieldStagger<fields::StaggeredCell, T_GatherField> const stagger;
            return CreateGatherForPusher<T_FieldGatherScheme>()(stagger(), gatheredBox.shift(cellCoord));
        }
    };


}
