
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/particles/ionizerModels/BoundElectronSetter.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/tunnelRate/TunnelRate_iface.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/tunnelRate/AlgorithmTunnelRate.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizedCurrentShape.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/CurrentDensityFromEnergy.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/traits/FieldStagger.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/meta/conversion/PointerEntry.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>
#include <acclib/random/PrngProvider.hpp>
#include <acclib/random/distributions/Uniform.hpp>
#include <acclib/random/methods/methods.hpp>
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
            struct TunnelRate_Impl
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

                using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
                using Distribution = acclib::random::distributions::Uniform<scalar_X>;
                using WorkerRandomStream = typename RandomHandleFactory::SamplerStreamType<Distribution>::type;
                WorkerRandomStream randomStream;

                using TVec = TilingDesc::TileCellSize;

                using CellValue_E = ElectricField::ValueType;
                using CellValue_B = MagneticField::ValueType;
                ACCLIB_ALIGN(electricBox, ElectricField::FieldViewType);
                ACCLIB_ALIGN(magneticBox, MagneticField::FieldViewType);
                ACCLIB_ALIGN(currentBox, CurrentField::FieldViewType);
                ACCLIB_ALIGN(
                    cachedElectricBox,
                    acclib::DataAccessor<acclib::SharedAccessor<CellValue_E, typename BlockRegion::FullTileSize, 1>>);
                ACCLIB_ALIGN(
                    cachedMagneticBox,
                    acclib::DataAccessor<acclib::SharedAccessor<CellValue_B, typename BlockRegion::FullTileSize, 0>>);

            public:
                TunnelRate_Impl(uint32_t const currentStep) : randomStream(RandomHandleFactory::makeRandomSource<Distribution>())
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto electricField = dc.get<ElectricField>(ElectricField::getName());
                    auto magneticField = dc.get<MagneticField>(MagneticField::getName());
                    auto currentDensityField = dc.get<CurrentField>(CurrentField::getName());
                    electricBox = electricField->getDeviceView();
                    magneticBox = magneticField->getDeviceView();
                    currentBox = currentDensityField->getDeviceView();
                }

                template<typename T_Executor>
                DEVICE_INLINE void collectiveFillCache(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    currentBox = currentBox.shift(blockOriginCell);

                    allocateFieldCaches(worker);
                    copyBlock(worker, cachedMagneticBox, magneticBox.shift(blockOriginCell));
                    copyBlock(worker, cachedElectricBox, electricBox.shift(blockOriginCell));

                    worker.sync();
                }

                template<typename T_Executor>
                DEVICE_INLINE void allocateFieldCaches(T_Executor const& worker)
                {
                    cachedMagneticBox = CachedAccessor::create<0, CellValue_B>(worker, BlockRegion());
                    cachedElectricBox = CachedAccessor::create<1, CellValue_E>(worker, BlockRegion());
                }

                template<typename T_Executor, typename T_TileCache, typename T_FieldView>
                DEVICE_INLINE static void copyBlock(T_Executor const& worker, T_TileCache& tileCache, T_FieldView fieldView)
                {
                    acclib::math::operation::Assign assign;
                    makeLockstepCellLoop<BlockRegion>()(worker, assign, tileCache, fieldView);
                }

                template<typename T_Executor>
                DEVICE_INLINE void init(
                    [[maybe_unused]] T_Executor const& worker,
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)
                {
                    this->randomStream.init(randomStateIndex(localTileOffset, randomSlotIdx));
                }

                DEVICE_INLINE static auto randomStateIndex(NdVector<spatialDims> const& localTileOffset, uint32_t const randomSlotIdx)
                {
                    auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                    numRandomStatesPerTile.x() = PageType::pageCapacity;
                    auto stateIndex = localTileOffset * numRandomStatesPerTile;
                    stateIndex.x() += static_cast<int>(randomSlotIdx);
                    return stateIndex;
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t spawnCount(T_Executor const& worker, PageType& ionPage, int slotIdx)
                {
                    auto particle = ionPage[slotIdx];
                    vecD_X pos = particle[position_];
                    NdVector<TVec::dim> particleCellCoord = cellCoordInTile(particle);
                    auto const gatherAtParticle = [&](auto& tileCache, auto const stagger)
                    { return FieldGatherScheme()(tileCache.shift(particleCellCoord), pos, stagger); };
                    CellValue_E eFieldScale = gatherAtParticle(
                        cachedElectricBox,
                        plasmasim::traits::FieldStagger<fields::StaggeredCell, ElectricField>{}());
                    CellValue_B bFieldScale = gatherAtParticle(
                        cachedMagneticBox,
                        plasmasim::traits::FieldStagger<fields::StaggeredCell, MagneticField>{}());

                    IonizerRule ionizeRule;
                    auto ionizeOutcome = ionizeRule(bFieldScale, eFieldScale, particle, this->randomStream(worker));
                    IonizationCurrentDeposit<T_ProducedSpecies, spatialDims, T_ElectronCurrentModel>{}(
                        worker,
                        ionizeOutcome,
                        particle[weighting_],
                        pos,
                        eFieldScale,
                        currentBox.shift(particleCellCoord));

                    return ionizeOutcome.freedMacroTotal;
                }

                template<typename T_IonRef>
                DEVICE_INLINE static NdVector<TVec::dim> cellCoordInTile(T_IonRef& particle)
                {
                    int const cellInTileIdx = particle[cellInTile_];
                    return acclib::math::linearToNdCoords(TVec::toRuntimeVector(), cellInTileIdx);
                }

                template<typename T_hostIon, typename T_freedElectron, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    IdCounter& idCounter,
                    T_hostIon& hostIon,
                    T_freedElectron& freedElectron)
                {
                    namespace particleOps = acclib::particles::operations;
                    freedElectron[multiplicityTag_] = 1u;
                    scalar_X const weighting = hostIon[weighting_];

                    auto electronReplica = particleOps::withoutAttributes<acclib::mp_list<multiplicityTag, momentum>>(freedElectron);

                    electronReplica.derive(worker, idCounter, hostIon);

                    splitMomentumByMass(weighting, hostIon, freedElectron);

                    scalar_X const orbitalElectronCount = scalar_X(hostIon[heldElectrons_]) - 1._X;
                    plasmasim::particles::ionizerModels::BoundElectronSetter{}(hostIon, orbitalElectronCount);
                }

            private:
                template<typename T_hostIon, typename T_freedElectron>
                DEVICE_INLINE static void splitMomentumByMass(
                    scalar_X const weighting,
                    T_hostIon& hostIon,
                    T_freedElectron& freedElectron)
                {
                    scalar_X const hostIonMass = plasmasim::traits::attribute::particleMassOf(weighting, hostIon);
                    scalar_X const freedElectronMass = plasmasim::traits::attribute::particleMassOf(weighting, freedElectron);

                    vec3_X const freedElectronMomentum(hostIon[momentum_] * (freedElectronMass / hostIonMass));
                    freedElectron[momentum_] = freedElectronMomentum;
                    hostIon[momentum_] -= freedElectronMomentum;
                }
            };

        }
    }
}
