
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/particles/ionizerModels/BoundElectronSetter.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/barrier/BarrierRates.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/barrier/Barrier_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizationCurrentDeposit.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/traits/FieldStagger.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/SharedAccessor.hpp>
#include <acclib/meta/conversion/PointerEntry.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace ionizerModels
        {
            template<
                typename T_IonizerRule,
                typename T_ProducedSpecies,
                typename T_ElectronCurrentModel,
                typename T_SrcParticleGroup>
            struct Barrier_Impl
            {
                using TargetSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_ProducedSpecies>;
                using SourceSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SrcParticleGroup>;

                using PageType = typename SourceSpecies::PageType;

                using FieldGatherScheme = typename acclib::traits::AliasUnwrap<
                    typename acclib::traits::FlagTypeLookup<PageType, interpolation<>>::type>::type;

                using LowerHalo = typename plasmasim::traits::HaloOf<FieldGatherScheme>::LowerHalo;
                using UpperHalo = typename plasmasim::traits::HaloOf<FieldGatherScheme>::UpperHalo;

                using BlockRegion = TileDescription<typename TilingDesc::TileCellSize, LowerHalo, UpperHalo>;

                BlockRegion StencilBlockLayout;

            private:
                using IonizerRule = T_IonizerRule;

                using TVec = TilingDesc::TileCellSize;

                using CellValue_E = ElectricField::ValueType;
                ElectricField::FieldViewType electricBox;
                CurrentField::FieldViewType currentBox;
                ACCLIB_ALIGN(
                    cachedElectricBox,
                    acclib::DataAccessor<acclib::SharedAccessor<CellValue_E, typename BlockRegion::FullTileSize, 1>>);

            public:
                Barrier_Impl(uint32_t const currentStep)
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto electricField = dc.get<ElectricField>(ElectricField::getName());
                    auto currentDensityField = dc.get<CurrentField>(CurrentField::getName());
                    electricBox = electricField->getDeviceView();
                    currentBox = currentDensityField->getDeviceView();
                }

                template<typename T_Executor>
                DEVICE_INLINE void collectiveFillCache(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    currentBox = currentBox.shift(blockOriginCell);
                    loadElectricTile(worker, blockOriginCell);
                    worker.sync();
                }

                template<typename T_Executor>
                DEVICE_INLINE void init(
                    [[maybe_unused]] T_Executor const& worker,
                    [[maybe_unused]] NdVector<spatialDims> const& localTileOffset,
                    [[maybe_unused]] uint32_t const randomSlotIdx)
                {
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t spawnCount(T_Executor const& worker, PageType& ionPage, int slotIdx)
                {
                    auto particle = ionPage[slotIdx];
                    vecD_X pos = particle[position_];
                    NdVector<TVec::dim> const particleCellCoord
                        = acclib::math::linearToNdCoords(TVec::toRuntimeVector(), static_cast<int>(particle[cellInTile_]));
                    CellValue_E eFieldScale = electricFieldAt(particleCellCoord, pos);

                    auto const ionizeOutcome = IonizerRule{}(eFieldScale, particle);
                    IonizationCurrentDeposit<T_ProducedSpecies, spatialDims, T_ElectronCurrentModel>{}(
                        worker,
                        ionizeOutcome,
                        particle[weighting_],
                        pos,
                        eFieldScale,
                        currentBox.shift(particleCellCoord));

                    return ionizeOutcome.freedMacroTotal;
                }

                template<typename T_hostIon, typename T_freedElectron, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    IdCounter& idCounter,
                    T_hostIon& hostIon,
                    T_freedElectron& freedElectron)
                {
                    scalar_X const weighting = hostIon[weighting_];
                    deriveFromHostIon(worker, idCounter, hostIon, freedElectron);

                    scalar_X const hostIonMass = plasmasim::traits::attribute::particleMassOf(weighting, hostIon);
                    scalar_X const freedElectronMass = plasmasim::traits::attribute::particleMassOf(weighting, freedElectron);

                    vec3_X const freedElectronMomentum(hostIon[momentum_] * (freedElectronMass / hostIonMass));
                    freedElectron[momentum_] = freedElectronMomentum;
                    hostIon[momentum_] -= freedElectronMomentum;

                    plasmasim::particles::ionizerModels::BoundElectronSetter{}(hostIon, scalar_X(hostIon[heldElectrons_]) - 1._X);
                }

            private:
                template<typename T_Executor, typename T_hostIon, typename T_freedElectron>
                DEVICE_INLINE static void deriveFromHostIon(
                    T_Executor const& worker,
                    IdCounter& idCounter,
                    T_hostIon& hostIon,
                    T_freedElectron& freedElectron)
                {
                    namespace particleOps = acclib::particles::operations;
                    freedElectron[multiplicityTag_] = 1u;
                    particleOps::withoutAttributes<acclib::mp_list<multiplicityTag, momentum>>(freedElectron)
                        .derive(worker, idCounter, hostIon);
                }

                DEVICE_INLINE CellValue_E electricFieldAt(NdVector<TVec::dim> const& particleCellCoord, vecD_X pos)
                {
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, ElectricField> const eStagger;
                    return FieldGatherScheme()(cachedElectricBox.shift(particleCellCoord), pos, eStagger());
                }

                template<typename T_Executor>
                DEVICE_INLINE void loadElectricTile(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    cachedElectricBox = CachedAccessor::create<1, CellValue_E>(worker, BlockRegion());
                    acclib::math::operation::Assign assign;
                    makeLockstepCellLoop<BlockRegion>()(worker, assign, cachedElectricBox, electricBox.shift(blockOriginCell));
                }
            };

        }
    }
}
