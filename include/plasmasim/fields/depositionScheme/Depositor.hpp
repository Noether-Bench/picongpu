
#pragma once

#include "plasmasim/particles/traits/CurrentDepositorTrait.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/mappings/kernel/StepTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_DepositPolicy, typename T_EnableCheck = void>
        struct Depositor;

        template<typename T_DepositPolicy>
        struct Depositor<T_DepositPolicy, typename std::enable_if<T_DepositPolicy::stridedTiling>::type>
        {
            template<
                uint32_t T_region,
                typename T_CellGeometry,
                typename T_CurrentKernel,
                typename T_PageSolver,
                typename T_CurrentFieldBox,
                typename T_PtclBoxView>
            void execute(
                T_CellGeometry const& cellSetup,
                T_CurrentKernel const& currentKernel,
                T_PageSolver const& pageSolver,
                T_CurrentFieldBox const& currentBox,
                T_PtclBoxView const& ptclBox) const
            {
                using StencilSpanPerDim = typename acclib::math::CT::add<
                    typename plasmasim::traits::HaloOf<typename T_PageSolver::ParticleDepositor>::LowerHalo,
                    typename plasmasim::traits::HaloOf<typename T_PageSolver::ParticleDepositor>::UpperHalo>::type;
                using MaxStencilSpan = typename acclib::math::CT::max<StencilSpanPerDim>::type;
                using TileCellMinSize = typename acclib::math::CT::min<TileCellSize>::type;

                constexpr uint32_t skipTileCells
                    = (MaxStencilSpan::value + TileCellMinSize::value - 1u) / TileCellMinSize::value;
                auto tiler = makeStepAreaTiler<T_region, skipTileCells + 1u>(cellSetup);

                constexpr auto elemsPerBlock = T_PtclBoxView::pageCapacity * T_DepositPolicy::workersPerElem;
                do
                {
                    ACCLIB_LOCKSTEP_KERNEL(currentKernel)
                        .template config<elemsPerBlock>(tiler.launchGridExtent())(tiler, ptclBox, pageSolver, currentBox);
                } while(tiler.next());
            }
        };

        template<typename T_DepositPolicy>
        struct Depositor<T_DepositPolicy, typename std::enable_if<!T_DepositPolicy::stridedTiling>::type>
        {
            template<
                uint32_t T_region,
                typename T_CellGeometry,
                typename T_CurrentKernel,
                typename T_PageSolver,
                typename T_CurrentFieldBox,
                typename T_PtclBoxView>
            void execute(
                T_CellGeometry const& cellSetup,
                T_CurrentKernel const& currentKernel,
                T_PageSolver const& pageSolver,
                T_CurrentFieldBox const& currentBox,
                T_PtclBoxView const& ptclBox) const
            {
                auto const tiler = makeAreaTiler<T_region>(cellSetup);

                constexpr auto elemsPerBlock = T_PtclBoxView::pageCapacity * T_DepositPolicy::workersPerElem;
                ACCLIB_LOCKSTEP_KERNEL(currentKernel)
                    .template config<elemsPerBlock>(tiler.launchGridExtent())(tiler, ptclBox, pageSolver, currentBox);
            }
        };

    }
}
