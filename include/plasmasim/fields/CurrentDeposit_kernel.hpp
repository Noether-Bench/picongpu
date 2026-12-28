
#pragma once

#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/depositionScheme/Cache.hpp"
#include "plasmasim/fields/depositionScheme/Strategy_iface.hpp"
#include "plasmasim/traits/attribute/WeightAttenuation.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/workerTeam.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/particles/algorithm/IndexSweep.hpp>
#include <acclib/particles/page_types.hpp>
#include <acclib/particles/views/StoreView.hpp>
#include <acclib/types.hpp>

#include <type_traits>
#include <utility>

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_CacheBlockLayout>
        struct KernelDepositCurrent
        {
            template<typename Mapping, typename PtclBox, typename PageSolver, typename CurrentFieldBox, typename T_Executor>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                Mapping tiler,
                PtclBox boxPtcl,
                PageSolver pageSolver,
                CurrentFieldBox currentDensityField) const
            {
                NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

                auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, boxPtcl, linearTileIdx);

                if(!particleLoop.hasPtcls())
                    return;

                using Strategy = currentDeposit::traits::SelectStrategy_t<PageSolver>;
                auto const tileCurrent
                    = currentDensityField.shift(tileOriginCell<typename Mapping::TileCellSize>(linearTileIdx));

                auto cachedCurrent = detail::Cache<Strategy>::template create<T_CacheBlockLayout>(worker, tileCurrent);

                depositTileParticles(worker, particleLoop, pageSolver, cachedCurrent);

                detail::Cache<Strategy>::template flush<T_CacheBlockLayout>(worker, cachedCurrent, tileCurrent);
            }

            template<typename TileCellSize>
            HOST_DEVICE_INLINE static NdVector<spatialDims> tileOriginCell(NdVector<spatialDims> const& tileIdx)
            {
                return tileIdx * TileCellSize::toRuntimeVector();
            }

            template<typename T_Executor, typename ParticleLoop, typename PageSolver, typename TileCurrent>
            DEVICE_INLINE static void depositTileParticles(
                T_Executor const& worker,
                ParticleLoop const& particleLoop,
                PageSolver& pageSolver,
                TileCurrent& cachedCurrent)
            {
                worker.sync();

                particleLoop([&cachedCurrent, &pageSolver](auto const& laneExecutor, auto& particle)
                                { pageSolver(laneExecutor, cachedCurrent, particle); });

                worker.sync();
            }
        };

        template<typename T_ParticleDepositor, typename MomentumVelocity, typename TVec>
        struct PageCurrentSolver
        {
            using ParticleDepositor = T_ParticleDepositor;

            HOST_DEVICE_INLINE PageCurrentSolver(scalar_X const timeStepSize) : m_timeStepSize(timeStepSize)
            {
            }

            template<typename CurrentDensityBox, typename T_ParticleRef, typename T_Executor>
            DEVICE_INLINE void operator()(T_Executor const& worker, CurrentDensityBox& currentBox, T_ParticleRef& particle)
            {
                scalar_X const charge = depositedCharge(particle);
                vecD_X const pos = particle[position_];
                auto currentBoxAtCell = currentBox.shift(cellOfParticle(particle));

                vec3_X const vel = particleVelocity(particle);
                ParticleDepositor particleDepositor;
                particleDepositor(worker, currentBoxAtCell, pos, vel, charge, m_timeStepSize);
            }

        private:
            template<typename T_ParticleRef>
            DEVICE_INLINE static scalar_X depositedCharge(T_ParticleRef& particle)
            {
                auto const clampedWeighting = plasmasim::traits::attribute::getAttenuatedWeight(particle);
                return plasmasim::traits::attribute::weightedCharge(clampedWeighting, particle);
            }

            template<typename T_ParticleRef>
            DEVICE_INLINE static NdVector<spatialDims> cellOfParticle(T_ParticleRef& particle)
            {
                int const cellInTileIdx = particle[cellInTile_];
                return acclib::math::linearToNdCoords(TVec::toRuntimeVector(), cellInTileIdx);
            }

            template<typename T_ParticleRef>
            DEVICE_INLINE static vec3_X particleVelocity(T_ParticleRef& particle)
            {
                scalar_X const weighting = particle[weighting_];
                MomentumVelocity velocityFunctor;
                return velocityFunctor(particle[momentum_], plasmasim::traits::attribute::particleMassOf(weighting, particle));
            }

            ACCLIB_ALIGN(m_timeStepSize, scalar_32 const);
        };

        namespace traits
        {
            template<typename ParticleDepositor, typename MomentumVelocity, typename TVec>
            struct DepositStrategyOf<PageCurrentSolver<ParticleDepositor, MomentumVelocity, TVec>>
            {
                using type = SelectStrategy_t<ParticleDepositor>;
            };
        }
    }
}
