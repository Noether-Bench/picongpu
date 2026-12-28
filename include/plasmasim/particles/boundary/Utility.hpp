
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/Environment.hpp>
#include <acclib/boundary/Utility.hpp>
#include <acclib/mappings/kernel/IntervalTiling.hpp>

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            HOST_INLINE std::vector<uint32_t> listAxisExchanges()
            {
                auto const exchangeCount = ExchangeCount<spatialDims>::value;
                auto result = std::vector<uint32_t>{};
                for(uint32_t exchange = 1u; exchange < exchangeCount; ++exchange)
                    if(acclib::boundary::isFaceExchange(exchange))
                        result.push_back(exchange);
                return result;
            }

            template<typename T_ParticleGroup>
            HOST_INLINE uint32_t queryEdgeOffsetCells(T_ParticleGroup const& species, uint32_t exchangeMode)
            {
                uint32_t axis = acclib::boundary::exchangeAxis(exchangeMode);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                return species.boundaryConfig()[axis].offset;
            }

            template<typename T_ParticleGroup>
            HOST_INLINE void queryGhostBounds(
                T_ParticleGroup const& species,
                uint32_t exchangeMode,
                acclib::NdVector<spatialDims>& begin,
                acclib::NdVector<spatialDims>& end)
            {
                auto axis = acclib::boundary::exchangeAxis(exchangeMode);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                auto edgeOffsetCells = queryEdgeOffsetCells(species, exchangeMode);
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                auto const tilingDescription = species.cellDescriptor();
                auto const guardCellExtent
                    = tilingDescription.getGuardingTileCells() * tilingDescription.getTileCellSize();
                begin = gridPartition.getGlobalRegion().offset - guardCellExtent;
                end = begin + gridPartition.getGlobalRegion().size + guardCellExtent * 2;
                if(acclib::boundary::isLowerSide(exchangeMode))
                    end[axis] = begin[axis] + guardCellExtent[axis] + edgeOffsetCells;
                if(acclib::boundary::isUpperSide(exchangeMode))
                    begin[axis] = end[axis] - (guardCellExtent[axis] + edgeOffsetCells);
            }

            template<typename T_ParticleGroup>
            HOST_INLINE void queryInteriorBounds(
                T_ParticleGroup const& species,
                uint32_t exchangeMode,
                acclib::NdVector<spatialDims>& begin,
                acclib::NdVector<spatialDims>& end)
            {
                auto axis = acclib::boundary::exchangeAxis(exchangeMode);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                auto edgeOffsetCells = queryEdgeOffsetCells(species, exchangeMode);
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                auto const tilingDescription = species.cellDescriptor();
                auto const guardCellExtent
                    = tilingDescription.getGuardingTileCells() * tilingDescription.getTileCellSize();
                begin = gridPartition.getGlobalRegion().offset - guardCellExtent;
                end = begin + gridPartition.getGlobalRegion().size + guardCellExtent * 2;
                if(acclib::boundary::isLowerSide(exchangeMode))
                    begin[axis] += guardCellExtent[axis] + edgeOffsetCells;
                if(acclib::boundary::isUpperSide(exchangeMode))
                    end[axis] -= guardCellExtent[axis] + edgeOffsetCells;
            }

            template<typename T_ParticleGroup>
            HOST_INLINE void queryInteriorBounds(
                T_ParticleGroup const& species,
                acclib::NdVector<spatialDims>& begin,
                acclib::NdVector<spatialDims>& end)
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                begin = gridPartition.getGlobalRegion().offset;
                end = begin + gridPartition.getGlobalRegion().size;
                auto const neighbourMask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                for(auto exchangeMode : listAxisExchanges())
                {
                    auto axis = acclib::boundary::exchangeAxis(exchangeMode);
                    if(axis >= spatialDims)
                        throw std::runtime_error("The used exchange results into an invalid selected axis.");
                    auto edgeOffsetCells = queryEdgeOffsetCells(species, exchangeMode);
                    if(acclib::boundary::isLowerSide(exchangeMode))
                        begin[axis] += edgeOffsetCells;
                    if(acclib::boundary::isUpperSide(exchangeMode))
                        end[axis] -= edgeOffsetCells;
                }
            }

            template<typename T_ParticleGroup>
            HOST_INLINE auto getTilerFactory(T_ParticleGroup& species, uint32_t exchangeMode)
            {
                auto tilingDescription = species.cellDescriptor();
                auto firstTileCell = acclib::NdVector<spatialDims>::create(0);
                auto numTileCells = tilingDescription.getGridTileCells();

                uint32_t const axis = acclib::boundary::exchangeAxis(exchangeMode);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                numTileCells[axis] = 1;
                auto const edgeOffsetCells = queryEdgeOffsetCells(species, exchangeMode);
                auto const offsetTileCells
                    = (edgeOffsetCells + TileCellSize::toRuntimeVector()[axis] - 1) / TileCellSize::toRuntimeVector()[axis];
                auto const guardLayerTileCells = tilingDescription.getGuardingTileCells()[axis];
                if(acclib::boundary::isLowerSide(exchangeMode))
                    firstTileCell[axis] = guardLayerTileCells - 1 + offsetTileCells;
                else
                    firstTileCell[axis]
                        = tilingDescription.getGridTileCells()[axis] - guardLayerTileCells - offsetTileCells;
                return acclib::IntervalTilerFactory<spatialDims>{firstTileCell, numTileCells};
            }

        }
    }
}
