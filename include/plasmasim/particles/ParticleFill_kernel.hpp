
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/traits/DensityScaleTrait.hpp"

#include <acclib/kernel/atomic.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/PitchedAccessor.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/meta/conversion/ExpandAndDropFromList.hpp>

namespace plasmasim
{
    template<typename T_DensityGenerator>
    DEVICE_INLINE scalar_X evalRealDensity(
        NdVector<spatialDims> const& absoluteCellOffset,
        T_DensityGenerator& densityGenerator,
        scalar_X const speciesDensityFactor)
    {
        ACCLIB_CASSERT_MSG(
            Density_profile_requires_positive_BASE_DENSITY,
            REFERENCE_DENSITY > scalar_X(0.0));

        scalar_X const value = densityGenerator(absoluteCellOffset) * REFERENCE_DENSITY * speciesDensityFactor;
        return value;
    }

    template<typename T_ParticleGroup>
    struct ParticleFillKernel
    {
        template<
            typename T_DensityGenerator,
            typename T_PositionProvider,
            typename T_PtclBox,
            typename T_Tiling,
            typename T_Executor>
        DEVICE_INLINE void operator()(
            T_Executor const& worker,
            T_DensityGenerator densityGenerator,
            T_PositionProvider placementFunctor,
            NdVector<spatialDims> const globalVoxelOffset,
            T_PtclBox pb,
            IdCounter idCounter,
            T_Tiling tiler) const
        {
            constexpr int pageCapacity = T_PtclBox::pageCapacity;
            constexpr uint32_t cellsPerTileCell = acclib::math::CT::extentProd<TileCellSize>::type::value;
            using PagePtr = typename T_PtclBox::PagePtr;
            using PageType = typename T_PtclBox::PageType;
            using ParticleRef = typename PageType::ParticleRef;
            NdVector<spatialDims> const tileCells(tiler.getGridTileCells());

            ACCLIB_SMEM(worker, finished, int);
            ACCLIB_SMEM(worker, destPages, memory::Array<PagePtr, 2u>);
            ACCLIB_SMEM(worker, destFillCount, int);

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            NdVector<spatialDims> const localTileOffset(linearTileIdx - tiler.getGuardingTileCells());
            NdVector<spatialDims> const tileCellExtent = TileCellSize::toRuntimeVector();
            NdVector<spatialDims> const tileOriginCell = globalVoxelOffset + localTileOffset * tileCellExtent;
            scalar_X const speciesDensityFactor = traits::DensityScaleTrait<T_ParticleGroup>::type::sampleField();
            auto const cellVolume = sim.scaledUnits.getCellExtent().componentProduct();

            auto forEachCellInTile = workerTeam::makeIndexSweep<cellsPerTileCell>(worker);

            auto numPartsPerCellLane = workerTeam::makeWorkerVar<uint32_t>(forEachCellInTile, 0u);
            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader([&]() { finished = 1; });

            worker.sync();

            auto placementFunctorLane = forEachCellInTile(
                [&](int32_t const idx, uint32_t& numPartsPerCell)
                {
                    NdVector<spatialDims> const tileCellCoord = acclib::math::linearToNdCoords(tileCellExtent, idx);

                    NdVector<spatialDims> const absoluteCellOffset = tileOriginCell + tileCellCoord;
                    scalar_X const physicalDensity = evalRealDensity(absoluteCellOffset, densityGenerator, speciesDensityFactor);

                    scalar_X const volatile expectedPartsPerCell = physicalDensity * cellVolume;

                    auto cellPlacement = placementFunctor(forEachCellInTile.acquireWorker(), localTileOffset);

                    if(expectedPartsPerCell > 0.0_X)
                        numPartsPerCell
                            = cellPlacement.template macroCountForCell<ParticleRef>(expectedPartsPerCell);

                    if(numPartsPerCell > 0)
                    {
                        kernel::concurrentExchange(worker, &finished, 0, ::alpaka::hierarchy::Threads{});
                    }

                    return cellPlacement;
                },
                numPartsPerCellLane);

            worker.sync();

            if(finished == 1)
                return;

            onlyLeader(
                [&]()
                {
                    auto& tileCell = pb.getTileCell(linearTileIdx);
                    int const numParticlesLastPage = static_cast<int>(tileCell.getSizeLastPage());
                    bool const lastPageHasRoom = numParticlesLastPage != pageCapacity && numParticlesLastPage != 0;

                    destFillCount = lastPageHasRoom ? numParticlesLastPage : 0;
                    destPages[0] = lastPageHasRoom ? pb.getLastPage(linearTileIdx) : PagePtr{};
                    destPages[1] = PagePtr{};
                });

            worker.sync();

            do
            {
                int prevFillCount = destFillCount;

                worker.sync();

                auto destParticleSlotLane = forEachCellInTile(
                    [&](uint32_t const idx, uint32_t& numPartsPerCell)
                    {
                        int destParticleSlot = -1;
                        if(numPartsPerCell > 0u)
                        {
                            destParticleSlot
                                = alpaka::atomicAdd(worker.getAccelerator(), &destFillCount, 1, ::alpaka::hierarchy::Threads{});
                            numPartsPerCell--;
                        }
                        return destParticleSlot;
                    },
                    numPartsPerCellLane);

                worker.sync();

                onlyLeader(
                    [&]()
                    {
                        if(prevFillCount == destFillCount)
                        {
                            finished = 1;
                        }
                        else
                        {
                            for(int i = 0; i < 2; ++i)
                                if(!destPages[i].isValid() && destFillCount > i * pageCapacity)
                                {
                                    destPages[i] = pb.getEmptyPage(worker);
                                    pb.setAsLastPage(worker, destPages[i], linearTileIdx);
                                }
                        }
                    });

                worker.sync();
                if(!finished)
                {
                    forEachCellInTile(
                        [&](uint32_t const idx, int const destParticleSlot, auto& placementFunctor)
                        {
                            if(destParticleSlot != -1)
                            {
                                auto particle = destPages[destParticleSlot / pageCapacity][destParticleSlot % pageCapacity];
                                initNewParticle<PageType>(worker, idCounter, particle, idx, placementFunctor);
                            }
                        },
                        destParticleSlotLane,
                        placementFunctorLane);

                    worker.sync();

                    onlyLeader(
                        [&]()
                        {
                            if(destFillCount >= pageCapacity)
                            {
                                destPages[0] = destPages[1];
                                destPages[1] = PagePtr{};
                                destFillCount -= pageCapacity;
                            }
                        });
                    worker.sync();
                }
            } while(finished != 1);
        }

    private:
        template<typename T_PageType, typename T_Executor, typename T_ParticleRef, typename T_CellPlacement>
        DEVICE_INLINE static void initNewParticle(
            T_Executor const& worker,
            IdCounter& idCounter,
            T_ParticleRef& particle,
            uint32_t const cellIndexInTile,
            T_CellPlacement& cellPlacement)
        {
            using FullAttrList = typename T_PageType::AttributeTypeList;
            using excludedAttrs = acclib::mp_list<position<>, multiplicityTag, cellInTile, weighting>;
            using InitAttrList = typename ExpandAndDropFromList<FullAttrList, excludedAttrs>::type;

            meta::IndexSweep<InitAttrList, ResetAttribute<boost::mpl::_1>> resetParticleAttributes;

            resetParticleAttributes(worker, idCounter, particle);
            particle[multiplicityTag_] = 1;
            particle[cellInTile_] = cellIndexInTile;
            cellPlacement(worker, particle);
        }
    };

}
