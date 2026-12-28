
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratchOperations.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/particles/ionizerModels/BoundElectronSetter.hpp"
#include "plasmasim/particles/ionizerModels/byImpact/AverageCharge/AlgorithmAverageCharge.hpp"
#include "plasmasim/particles/ionizerModels/byImpact/AverageCharge/AverageCharge_iface.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/DataAccessor.hpp>
#include <acclib/memory/boxes/SharedAccessor.hpp>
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
            template<typename T_IonizerRule, typename T_ProducedSpecies, typename T_SrcParticleGroup>
            struct AverageCharge_Impl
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

                struct MaxEnergyLimit
                {
                    static constexpr scalar_X maxEnergyLimit = particles::ionizerModels::screeningFitConstants::LIMIT_MAX_ENERGY;
                };

            private:
                using IonizerRule = T_IonizerRule;

                using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
                using Distribution = acclib::random::distributions::Uniform<scalar_X>;
                using WorkerRandomStream = typename RandomHandleFactory::SamplerStreamType<Distribution>::type;
                WorkerRandomStream randomStream;

                using TileCellSize = TilingDesc::TileCellSize;

                using CellValue_NumberDensity = FieldScratch::ValueType;
                using CellValue_EnergyDensity = FieldScratch::ValueType;

                ACCLIB_ALIGN(numberDensityView, FieldScratch::FieldViewType);
                ACCLIB_ALIGN(energyDensityView, FieldScratch::FieldViewType);

                ACCLIB_ALIGN(
                    sharedNumberDensity,
                    acclib::DataAccessor<acclib::SharedAccessor<CellValue_NumberDensity, typename BlockRegion::FullTileSize, 0>>);
                ACCLIB_ALIGN(
                    sharedEnergyDensity,
                    acclib::DataAccessor<acclib::SharedAccessor<CellValue_EnergyDensity, typename BlockRegion::FullTileSize, 1>>);

            public:
                AverageCharge_Impl(uint32_t const currentStep) : randomStream(RandomHandleFactory::makeRandomSource<Distribution>())
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

                    ACCLIB_CASSERT_MSG(
                        _please_allocate_at_least_two_FieldTmp_slots_in_memory_param,
                        (fieldScratchNumSlots >= 2) && (sizeof(T_IonizerRule) != 0));
                    auto speciesDensity = dc.get<FieldScratch>(FieldScratch::getSimDataId(0));
                    auto energyDensityField = dc.get<FieldScratch>(FieldScratch::getSimDataId(1));

                    eventHub::assignTransactionEvent(depositCellMoments(dc, *speciesDensity, *energyDensityField, currentStep));

                    numberDensityView = speciesDensity->getDeviceView();
                    energyDensityView = energyDensityField->getDeviceView();
                }

            private:
                template<typename T_Deposit, typename T_SpeciesStore>
                static JobTicket depositAndExchange(FieldScratch& field, T_SpeciesStore& species, uint32_t const currentStep)
                {
                    computeFieldScratchValue<INNER + OUTER, T_Deposit>(field, species, currentStep);
                    JobTicket event = field.asyncExchange(eventHub::currentTransactionEvent());
                    event += field.asyncGatherExchange(event);
                    return event;
                }

                static JobTicket depositCellMoments(
                    DatasetRegistry& dc,
                    FieldScratch& numberDensityField,
                    FieldScratch& energyDensityField,
                    uint32_t const currentStep)
                {
                    numberDensityField.getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType(0.));
                    energyDensityField.getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType(0.));

                    auto densitySpecies = dc.get<SourceSpecies>(SourceSpecies::PageType::getName());

                    using NumberDensityDeposit = typename particleFieldDerivation::
                        CreateFieldScratchOperation_t<SourceSpecies, particleFieldDerivation::projectedAttributes::CountPerVolume>::FieldUpdater;
                    JobTicket numberDensityEvent
                        = depositAndExchange<NumberDensityDeposit>(numberDensityField, *densitySpecies, currentStep);

                    auto outParticleGroup = dc.get<TargetSpecies>(TargetSpecies::PageType::getName());

                    using EnergyDensityDeposit = typename particleFieldDerivation::CreateFieldScratchOperation_t<
                        TargetSpecies,
                        particleFieldDerivation::projectedAttributes::EnergyPerVolumeCutoff<MaxEnergyLimit>>::FieldUpdater;
                    JobTicket energyDensityEvent
                        = depositAndExchange<EnergyDensityDeposit>(energyDensityField, *outParticleGroup, currentStep);

                    return numberDensityEvent + energyDensityEvent;
                }

                HOST_DEVICE_INLINE static NdVector<spatialDims> randomStateCoord(
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)
                {
                    NdVector<spatialDims> stateCoord = localTileOffset;
                    stateCoord.x() = localTileOffset.x() * static_cast<int>(PageType::pageCapacity)
                                     + static_cast<int>(randomSlotIdx);
                    return stateCoord;
                }

                template<typename T_IonView>
                DEVICE_INLINE static NdVector<TileCellSize::dim> tileCellCoordOf(T_IonView& particle)
                {
                    int const cellInTileIdx = particle[cellInTile_];
                    return acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), cellInTileIdx);
                }

                template<typename T_SharedBox>
                DEVICE_INLINE static scalar_X gatherAtParticle(
                    T_SharedBox const& cache,
                    NdVector<TileCellSize::dim> const& particleCellCoord,
                    vecD_X const& pos)
                {
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, FieldScratch> const cellStagger;
                    FieldScratch::ValueType const valueAtParticle
                        = FieldGatherScheme()(cache.shift(particleCellCoord), pos, cellStagger());
                    return valueAtParticle[0];
                }

            public:
                template<typename T_Executor>
                DEVICE_INLINE void collectiveFillCache(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    sharedNumberDensity = CachedAccessor::create<0, CellValue_NumberDensity>(worker, BlockRegion());
                    sharedEnergyDensity = CachedAccessor::create<1, CellValue_EnergyDensity>(worker, BlockRegion());

                    auto fieldNumberDensityBlock = numberDensityView.shift(blockOriginCell);
                    auto fieldEnergyDensityBlock = energyDensityView.shift(blockOriginCell);
                    auto copyMoments = [](auto const&,
                                          auto& numberMoment,
                                          auto const& numberMomentSrc,
                                          auto& energyMoment,
                                          auto const& energyMomentSrc)
                    {
                        numberMoment = numberMomentSrc;
                        energyMoment = energyMomentSrc;
                    };
                    makeLockstepCellLoop<BlockRegion>()(
                        worker,
                        copyMoments,
                        sharedNumberDensity,
                        fieldNumberDensityBlock,
                        sharedEnergyDensity,
                        fieldEnergyDensityBlock);

                    worker.sync();
                }

                template<typename T_Executor>
                DEVICE_INLINE void init(
                    [[maybe_unused]] T_Executor const& worker,
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)
                {
                    this->randomStream.init(randomStateCoord(localTileOffset, randomSlotIdx));
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t spawnCount(T_Executor const& worker, PageType& ionPage, int slotIdx)
                {
                    auto particle = ionPage[slotIdx];
                    vecD_X const pos = particle[position_];
                    NdVector<TileCellSize::dim> const particleCellCoord = tileCellCoordOf(particle);

                    scalar_X const speciesDensity = gatherAtParticle(sharedNumberDensity, particleCellCoord, pos);
                    scalar_X const energyDensitySample = gatherAtParticle(sharedEnergyDensity, particleCellCoord, pos);

                    IonizerRule ionizeRule;
                    return ionizeRule(particle, speciesDensity, energyDensitySample, this->randomStream(worker));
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

                    shareMomentumByMass(hostIon, freedElectron, weighting);
                    releaseBoundElectron(hostIon);
                }

            private:
                template<typename T_hostIon, typename T_freedElectron>
                DEVICE_INLINE static void shareMomentumByMass(
                    T_hostIon& hostIon,
                    T_freedElectron& freedElectron,
                    scalar_X const weighting)
                {
                    scalar_X const hostIonMass = plasmasim::traits::attribute::particleMassOf(weighting, hostIon);
                    scalar_X const freedElectronMass = plasmasim::traits::attribute::particleMassOf(weighting, freedElectron);

                    vec3_X const freedElectronMomentum(hostIon[momentum_] * (freedElectronMass / hostIonMass));

                    freedElectron[momentum_] = freedElectronMomentum;
                    hostIon[momentum_] -= freedElectronMomentum;
                }

                template<typename T_hostIon>
                DEVICE_INLINE static void releaseBoundElectron(T_hostIon& hostIon)
                {
                    scalar_X orbitalElectronCount = hostIon[heldElectrons_];
                    orbitalElectronCount -= 1._X;
                    plasmasim::particles::ionizerModels::BoundElectronSetter{}(hostIon, orbitalElectronCount);
                }
            };

        }
    }
}
