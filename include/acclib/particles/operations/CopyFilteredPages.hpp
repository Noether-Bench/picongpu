
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/workerTeam/Worker.hpp"
#include "acclib/particles/Identifier.hpp"
#include "acclib/particles/operations/DropAttributes.hpp"
#include "acclib/types.hpp"

#include "acclib/math/vector/compile-time/Vector.hpp"

namespace acclib
{
    namespace particles
    {
        namespace operations
        {
            struct CopyFilteredPages
            {
                CopyFilteredPages() = default;

                template<
                    class T_DestPage,
                    class T_SrcView,
                    class T_Predicate,
                    class T_RegionTag,
                    class T_TagKey,
                    class T_Tiling,
                    typename T_ParticlePredicate>
                void operator()(
                    int& counter,
                    T_DestPage destPage,
                    T_SrcView inputParticleBox,
                    T_Predicate const particleSelector,
                    T_RegionTag const domainOriginCells,
                    T_TagKey const domainCellIdxKey,
                    T_Tiling tiler,
                    T_ParticlePredicate& ptclFilter)
                {
                    auto gridSize = tiler.launchGridExtent();
                    int const numBlocks = gridSize.componentProduct();
                    auto const guardTileCells = tiler.getGuardingTileCells();
#pragma omp parallel for
                    for(int flatBlockIdx = 0; flatBlockIdx < numBlocks; ++flatBlockIdx)
                    {
                        T_Predicate filter = particleSelector;
                        auto blockCoordND = acclib::math::linearToNdCoords(gridSize, flatBlockIdx);

                        using namespace acclib::particles::operations;

                        typedef T_DestPage TargetPageType;
                        typedef typename T_SrcView::PageType SourcePageType;
                        typedef typename T_SrcView::PagePtr SrcPagePtr;

                        typedef T_Tiling Mapping;
                        typedef typename Mapping::TileCellSize TileCellSize;


                        int const particlesPerPage = T_SrcView::pageCapacity;
                        int localSlotMap[particlesPerPage];

                        NdVector<Mapping::Dim> const linearTileIdx = tiler.getTileCellIndex(blockCoordND);
                        NdVector<Mapping::Dim> const tilePosition(
                            (linearTileIdx - guardTileCells) * tiler.getTileCellSize());
                        filter.setTileCellPosition(tilePosition);
                        auto accPtclFilter = ptclFilter(
                            1,
                            linearTileIdx - guardTileCells);
                        auto const tileCellExtent = TileCellSize::toRuntimeVector();

                        SrcPagePtr srcPagePtr = inputParticleBox.getFirstPage(linearTileIdx);

                        while(srcPagePtr.isValid())
                        {
                            int pageAcceptCount = 0;
                            for(int ptclInPageIdx = 0; ptclInPageIdx < particlesPerPage; ++ptclInPageIdx)
                            {
                                localSlotMap[ptclInPageIdx] = -1;
                                auto ptclSrc = (srcPagePtr[ptclInPageIdx]);
                                if(ptclSrc[multiplicityTag_] == 1 && filter(ptclSrc))
                                    if(accPtclFilter(
                                           1,
                                           ptclSrc))
                                        localSlotMap[ptclInPageIdx] = pageAcceptCount++;
                            }

                            int globalOrigin;
#pragma omp critical
                            {
                                globalOrigin = counter;
                                counter += pageAcceptCount;
                            }

                            for(int ptclInPageIdx = 0; ptclInPageIdx < particlesPerPage; ++ptclInPageIdx)
                            {
                                if(localSlotMap[ptclInPageIdx] != -1)
                                {
                                    auto ptclSrc = (srcPagePtr[ptclInPageIdx]);
                                    auto ptclDest = destPage[globalOrigin + localSlotMap[ptclInPageIdx]];
                                    auto ptclDestNoDomainIdx = withoutAttributes<T_TagKey>(ptclDest);
                                    ptclDestNoDomainIdx = ptclSrc;
                                    NdVector<Mapping::Dim> cellInTile = acclib::math::linearToNdCoords(
                                        tileCellExtent,
                                        static_cast<int>(ptclSrc[cellInTile_]));
                                    ptclDest[domainCellIdxKey] = domainOriginCells + tilePosition + cellInTile;
                                }
                            }
                            srcPagePtr = inputParticleBox.getNextPage(srcPagePtr);
                        }
                    }
                }
            };

        }
    }
}
