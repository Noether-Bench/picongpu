
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlStencilApply.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/algorithms/math/precision/FloatingPointQueries.hpp>
#include <acclib/dimensions/TileDescription.hpp>
#include <acclib/workerTeam.hpp>
#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace emSchemes
        {
            namespace curlStep
            {
                template<typename T_BCurlOp>
                class EStepOp : public StencilOp<T_BCurlOp>
                {
                public:
                    HOST_DEVICE_INLINE EStepOp() = default;

                    HOST_DEVICE_INLINE EStepOp(EStepOp const&) = default;

                    HOST_DEVICE_INLINE EStepOp& operator=(EStepOp const&) = default;

                    template<typename T_BView, typename T_EView>
                    DEVICE_INLINE void operator()(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_BView const bView,
                        T_EView eView)
                    {
                        constexpr auto c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();
                        eView() += curl(bView) * c2 * getTimeIncrement();
                    }

                    T_BCurlOp const curl = T_BCurlOp{};
                };

                template<typename T_ECurlOp>
                class BHalfStepOp : public StencilOp<T_ECurlOp>
                {
                public:
                    HOST_DEVICE_INLINE BHalfStepOp() = default;

                    HOST_DEVICE_INLINE BHalfStepOp(BHalfStepOp const&) = default;

                    HOST_DEVICE_INLINE BHalfStepOp& operator=(BHalfStepOp const&) = default;

                    template<typename T_EView, typename T_BView>
                    DEVICE_INLINE void operator()(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_EView const eView,
                        T_BView bView)
                    {
                        bView() -= curl(eView) * 0.5_X * getTimeIncrement();
                    }

                    T_ECurlOp const curl = T_ECurlOp{};
                };

                struct FieldStepKernel
                {
                    HOST_DEVICE_INLINE FieldStepKernel() = default;

                    HOST_DEVICE_INLINE FieldStepKernel(FieldStepKernel const&) = default;

                    HOST_DEVICE_INLINE FieldStepKernel& operator=(FieldStepKernel const&) = default;

                    template<
                        typename T_Executor,
                        typename T_Tiling,
                        typename T_StencilOp,
                        typename T_SrcView,
                        typename T_DestView>
                    DEVICE_INLINE void operator()(
                        T_Executor const& worker,
                        T_Tiling const tiler,
                        T_StencilOp stencilOp,
                        T_SrcView const inputField,
                        T_DestView outField) const
                    {
                        auto const blockOriginIdx
                            = tiler.getTileCellIndex(worker.blockDomainIndexND()) * TilingDesc::TileCellSize::toRuntimeVector();

                        using StencilSetup = acclib::TileDescription<
                            TileCellSize,
                            typename plasmasim::traits::LowerExtentOf<T_StencilOp>::type,
                            typename plasmasim::traits::UpperExtentOf<T_StencilOp>::type>;
                        acclib::math::operation::Assign assign;
                        auto inputFieldBlock = inputField.shift(blockOriginIdx);
                        auto stencilCacheLoader = makeLockstepCellLoop<StencilSetup>();
                        auto cachedInputField
                            = CachedAccessor::create<0u, typename T_SrcView::ValueType>(worker, StencilSetup{});
                        stencilCacheLoader(worker, assign, cachedInputField, inputFieldBlock);

                        worker.sync();

                        constexpr uint32_t cellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;
                        workerTeam::makeIndexSweep<cellsPerTile>(worker)(
                            [&](int32_t const linearIdx)
                            {
                                auto const idxInTileCell = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);
                                auto const absoluteCellIdx = blockOriginIdx + idxInTileCell;
                                stencilOp(
                                    absoluteCellIdx,
                                    cachedInputField.shift(idxInTileCell),
                                    outField.shift(absoluteCellIdx));
                            });
                    }
                };
            }
        }
    }
}
