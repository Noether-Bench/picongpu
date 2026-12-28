
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/AbsorberBase.hpp"
#include "plasmasim/fields/sponge/param.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/ExchangeTiling.hpp>
#include <acclib/mappings/simulation/DomainDecomposer.hpp>
#include <acclib/memory/dataRecords/Mask.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/memory/shared/Allocate.hpp>
#include <acclib/meta/IndexSweep.hpp>

#include <cstdint>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace exponential
            {
                struct DampingLayer
                {
                    uint32_t depth;
                    scalar_X decayRate;
                };

                struct BorderDampingFunctor
                {
                    template<typename T_AxisTag>
                    struct AbsorbAlongAxis
                    {
                        template<typename T_FieldBuffer, typename T_Tiling, typename T_Executor>
                        DEVICE_INLINE void operator()(
                            T_Executor const& worker,
                            T_Tiling& tiler,
                            NdVector<spatialDims> const& relNeighbourDir,
                            DampingLayer const& layer,
                            T_FieldBuffer& field) const
                        {
                            constexpr int axis = T_AxisTag::value;

                            if(relNeighbourDir[axis] == 0)
                                return;

                            using TileCellSize = typename T_Tiling::TileCellSize;
                            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

                            constexpr uint32_t cellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;

                            auto const numGuardTileCells = tiler.getGuardingTileCells();
                            NdVector<spatialDims> guardCellExtent(numGuardTileCells * TileCellSize::toRuntimeVector());

                            NdVector<spatialDims> const localDomainExtent
                                = tiler.getGridTileCells() * TileCellSize::toRuntimeVector();

                            int const stride = guardCellExtent[axis] * -relNeighbourDir[axis];
                            bool const towardsLowerEdge = relNeighbourDir[axis] < 0;

                            auto const depthIntoLayer = [&](int const cellCoord) -> int
                            {
                                if(towardsLowerEdge)
                                    return guardCellExtent[axis] - cellCoord + layer.depth - 1;
                                return guardCellExtent[axis] + cellCoord - localDomainExtent[axis] + layer.depth;
                            };

                            auto forEachParticleInPage = workerTeam::makeIndexSweep<cellsPerTile>(worker);

                            forEachParticleInPage(
                                [&](int32_t const linearIdx)
                                {
                                    NdVector<spatialDims> const tileCellCoord
                                        = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);

                                    NdVector<spatialDims> cell(linearTileIdx * TileCellSize::toRuntimeVector() + tileCellCoord);
                                    cell[axis] += stride;

                                    for(int factor = depthIntoLayer(cell[axis]); factor > 0; factor = depthIntoLayer(cell[axis]))
                                    {
                                        scalar_X const a = math::exp(-layer.decayRate * scalar_X(factor));
                                        field(cell) = field(cell) * a;
                                        cell[axis] += stride;
                                    }
                                });
                        }
                    };

                    template<typename T_FieldBuffer, typename T_Tiling, typename T_Executor>
                    DEVICE_INLINE void operator()(
                        T_Executor const& worker,
                        T_Tiling tiler,
                        DampingLayer const layer,
                        T_FieldBuffer field) const
                    {
                        NdVector<spatialDims> const relNeighbourDir
                            = Mask::getNeighbourOffsets<spatialDims>(tiler.getExchangeDirection());

                        using AxisIndexList = acclib::mp_iota<acclib::mp_int<spatialDims>>;

                        meta::IndexSweep<AxisIndexList, AbsorbAlongAxis<boost::mpl::_1>>
                            absorbAcrossAxes;

                        absorbAcrossAxes(worker, tiler, relNeighbourDir, layer, field);
                    }
                };

            }
        }
    }
}

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace exponential
            {
                class ExpDampingImpl : public AbsorberBase
                {
                public:
                    ExpDampingImpl(TilingDesc const cellSetup)
                        : AbsorberBase(FieldEdgeDamping::Kind::Exponential, cellSetup)
                    {
                    }

                    template<class DeviceFieldStore>
                    void run(scalar_X currentStep, DeviceFieldStore deviceView)
                    {
                        auto const& neighbourMask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                        bool const slideActive
                            = WindowSlider::sharedInstance().isSlideActive(static_cast<uint32_t>(currentStep));

                        for(uint32_t i = 1; i < ExchangeCount<spatialDims>::value; ++i)
                        {
                            if(X_GROUP_START % i != 0 || neighbourMask.isBitSet(i))
                                continue;

                            DampingLayer const layer = dampingLayerOf(i);

                            if(layer.depth == 0)
                                continue;

                            if(slideActive && i == Y_GROUP_START)
                                continue;

                            ExchangeTiling<GHOST_REGION, TilingDesc> tiler(cellSetup, i);

                            ACCLIB_LOCKSTEP_KERNEL(BorderDampingFunctor{})
                                .config(
                                    tiler.launchGridExtent(),
                                    TileCellSize{})(tiler, layer, deviceView);
                        }
                    }

                private:
                    DampingLayer dampingLayerOf(uint32_t const exchange) const
                    {
                        uint32_t direction = 0;
                        if(exchange >= Y_GROUP_START && exchange <= TOP)
                            direction = 1;
                        if(exchange >= Z_GROUP_START)
                            direction = 2;

                        uint32_t const side_index = exchange % 2;
                        return DampingLayer{layerThickness[direction][side_index], DAMPING_RATE[direction][side_index]};
                    }
                };

            }
        }
    }
}
