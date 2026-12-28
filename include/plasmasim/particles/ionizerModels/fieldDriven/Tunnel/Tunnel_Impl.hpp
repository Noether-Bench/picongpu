
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/particles/ionizerModels/BoundElectronSetter.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/IonizedCurrentShape.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/IonizationCurrentDeposit/CurrentDensityFromEnergy.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/Tunnel/AlgorithmTunnel.hpp"
#include "plasmasim/particles/ionizerModels/fieldDriven/Tunnel/Tunnel_iface.hpp"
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
            struct Tunnel_Impl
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
                ACCLIB_ALIGN(cachedElectricBox, DataAccessor<SharedAccessor<CellValue_E, typename BlockRegion::FullTileSize, 1>>);
                ACCLIB_ALIGN(cachedMagneticBox, DataAccessor<SharedAccessor<CellValue_B, typename BlockRegion::FullTileSize, 0>>);

            public:
                Tunnel_Impl(uint32_t const currentStep) : randomStream(RandomHandleFactory::makeRandomSource<Distribution>())
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto electricField = dc.get<ElectricField>(ElectricField::getName());
                    auto magneticField = dc.get<MagneticField>(MagneticField::getName());
                    auto currentDensityField = dc.get<CurrentField>(CurrentField::getName());
                    electricBox = electricField->getDeviceView();
                    magneticBox = magneticField->getDeviceView();
                    currentBox = currentDensityField->getDeviceView();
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

                    scalar_X const hostIonMass = plasmasim::traits::attribute::particleMassOf(weighting, hostIon);
                    scalar_X const freedElectronMass = plasmasim::traits::attribute::particleMassOf(weighting, freedElectron);

                    vec3_X const freedElectronMomentum(hostIon[momentum_] * (freedElectronMass / hostIonMass));

                    freedElectron[momentum_] = freedElectronMomentum;

                    hostIon[momentum_] -= freedElectronMomentum;

                    scalar_X orbitalElectronCount = hostIon[heldElectrons_];

                    orbitalElectronCount -= 1._X;

                    plasmasim::particles::ionizerModels::BoundElectronSetter{}(hostIon, orbitalElectronCount);
                }

                template<typename T_Executor>
                DEVICE_INLINE void collectiveFillCache(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    currentBox = currentBox.shift(blockOriginCell);

                    cachedMagneticBox = CachedAccessor::create<0, CellValue_B>(worker, BlockRegion());
                    cachedElectricBox = CachedAccessor::create<1, CellValue_E>(worker, BlockRegion());

                    acclib::math::operation::Assign assign;
                    auto magneticBlockView = magneticBox.shift(blockOriginCell);
                    auto collective = makeLockstepCellLoop<BlockRegion>();
                    collective(worker, assign, cachedMagneticBox, magneticBlockView);
                    auto electricBlockView = electricBox.shift(blockOriginCell);
                    collective(worker, assign, cachedElectricBox, electricBlockView);

                    worker.sync();
                }

                template<typename T_Executor>
                DEVICE_INLINE void init(
                    [[maybe_unused]] T_Executor const& worker,
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)
                {
                    auto randomOffset = NdVector<spatialDims>::create(0);
                    randomOffset.x() = randomSlotIdx;
                    auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                    numRandomStatesPerTile.x() = PageType::pageCapacity;
                    this->randomStream.init(localTileOffset * numRandomStatesPerTile + randomOffset);
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t spawnCount(T_Executor const& worker, PageType& ionPage, int slotIdx)
                {
                    auto particle = ionPage[slotIdx];
                    vecD_X pos = particle[position_];
                    int const cellInTileIdx = particle[cellInTile_];
                    NdVector<TVec::dim> particleCellCoord = acclib::math::linearToNdCoords(TVec::toRuntimeVector(), cellInTileIdx);
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, ElectricField> const eStagger;
                    CellValue_E eFieldScale = FieldGatherScheme()(cachedElectricBox.shift(particleCellCoord), pos, eStagger());
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, MagneticField> const bStagger;
                    CellValue_B bFieldScale = FieldGatherScheme()(cachedMagneticBox.shift(particleCellCoord), pos, bStagger());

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
            };

        }
    }
}
