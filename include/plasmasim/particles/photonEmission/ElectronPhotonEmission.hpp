
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include "plasmasim/algorithms/KineticEnergy.hpp"
#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/param/synchrotron_param.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/memory/buffers/GridStore.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace photonEmission
        {
            struct PhotonSpectrumModel
            {
                struct LogTablePosition
                {
                    int16_t index;
                    scalar_X fraction;
                };

                HOST_DEVICE_INLINE scalar_X interpolateInLogSpace(
                    GridStore<scalar_X, 2>::FieldViewType synchrotronTableBuff,
                    int const i,
                    LogTablePosition const position) const
                {
                    scalar_X const lowerTableValue = synchrotronTableBuff(NdVector<2>{position.index, i});
                    scalar_X const upperTableValue = synchrotronTableBuff(NdVector<2>{position.index + 1, i});
                    return math::pow(lowerTableValue, 1._X - position.fraction)
                           * math::pow(upperTableValue, position.fraction);
                }

                template<typename ElectricValueType, typename MagneticValueType>
                HOST_DEVICE_INLINE scalar_X transverseFieldSquared(
                    vec3_X const& vel,
                    ElectricValueType const& eFieldScale,
                    MagneticValueType const& bFieldScale) const
                {
                    scalar_X const velocityMagnitude = acclib::math::euclideanNorm(vel);
                    vec3_X const velocityCrossB = acclib::math::cross(vel, bFieldScale);
                    vec3_X const velocityDirection = vel / velocityMagnitude;
                    scalar_X const fieldAlongDirection = acclib::math::dot(velocityDirection, eFieldScale);
                    vec3_X const lorentzField = eFieldScale + velocityCrossB;

                    return acclib::math::dot(lorentzField, lorentzField) - fieldAlongDirection * fieldAlongDirection;
                }

                template<typename T_Executor, typename ElectricValueType, typename MagneticValueType, typename ParticleRef>
                HOST_DEVICE_INLINE scalar_X operator()(
                    T_Executor const& worker,
                    MagneticValueType const bFieldScale,
                    ElectricValueType const eFieldScale,
                    ParticleRef& sourceElectron,
                    scalar_64 uniformSample1,
                    scalar_64 uniformSample2,
                    GridStore<scalar_X, 2>::FieldViewType synchrotronTableBuff,
                    GridStore<int32_t, 1>::FieldViewType requirementFlagBuff) const
                {
                    constexpr scalar_64 zqPowerMin = params::ZqTableParams::zqPowerMin;
                    constexpr scalar_64 zqPowerMax = params::ZqTableParams::zqPowerMax;
                    constexpr scalar_X tableIntervalCount
                        = static_cast<scalar_X>(params::ZqTableParams::tableEntryCount - 1);
                    constexpr scalar_X logStepWidth
                        = (static_cast<scalar_X>(zqPowerMax - zqPowerMin) / tableIntervalCount);

                    constexpr scalar_X inverse_schwinger_field
                        = (-sim.scaledUnits.getElementaryCharge() * sim.scaledUnits.getReducedPlanck())
                          / (sim.scaledUnits.getLeptonMass() * sim.scaledUnits.getLeptonMass() * sim.scaledUnits.getLightVelocity()
                             * sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity());
                    constexpr scalar_X baseEmissionPrefactor
                        = sim.scaledUnits.getStepSize() * sim.scaledUnits.getElementaryCharge() / sim.scaledUnits.getReducedPlanck()
                          * sim.scaledUnits.getElementaryCharge() / sim.scaledUnits.getReducedPlanck()
                          * sim.scaledUnits.getLeptonMass() * sim.scaledUnits.getLightVelocity()
                          / (sim.scaledUnits.getPermittivity() * 4._X * PI);

                    scalar_X const squaredRandom = uniformSample1 * uniformSample1;
                    scalar_X const delta = squaredRandom * uniformSample1;

                    scalar_X const mass
                        = plasmasim::traits::attribute::particleMassOf(sourceElectron[weighting_], sourceElectron);
                    vec3_X const vel = MomentumVelocity()(sourceElectron[momentum_], mass);

                    scalar_X effectiveFieldSquared = transverseFieldSquared(vel, eFieldScale, bFieldScale);
                    if(effectiveFieldSquared <= 0)
                    {
                        return 0;
                    }
                    effectiveFieldSquared = math::sqrt(effectiveFieldSquared);


                    scalar_X const gamma = LorentzFactor()(sourceElectron[momentum_], mass);
                    scalar_X const chi = effectiveFieldSquared * gamma * inverse_schwinger_field;

                    scalar_64 const deltaComplementRatio = (1. - delta) / delta;
                    scalar_X const zq = 2._X / (3._X * chi) / deltaComplementRatio;

                    scalar_X const log2Parameter = math::log2(zq);
                    int16_t const index
                        = static_cast<int16_t>((log2Parameter - zqPowerMin) / logStepWidth);

                    scalar_X F1 = 0._X;
                    scalar_X F2 = 0._X;

                    if(index >= 0 && index < tableIntervalCount - 2)
                    {
                        auto const tableNodeValue = [&](int32_t const node) -> scalar_X
                        { return math::pow(2, zqPowerMin + logStepWidth * node); };
                        scalar_X zq1 = tableNodeValue(index);
                        scalar_X zq2 = tableNodeValue(index + 1);
                        scalar_X f = (zq - zq1) / (zq2 - zq1);
                        LogTablePosition const position{index, f};

                        F1 = interpolateInLogSpace(synchrotronTableBuff, 0, position);
                        F2 = interpolateInLogSpace(synchrotronTableBuff, 1, position);
                    }

                    scalar_X emissionPrefactor = baseEmissionPrefactor;

                    if constexpr(params::silenceRequirementWarning == false)
                    {
                        scalar_X validityMeasure1 = emissionPrefactor * 1.5_X * math::pow(chi, 2._X / 3._X) / gamma;
                        scalar_X validityMeasure2 = emissionPrefactor * 0.5_X * chi / gamma;

                        if(validityMeasure1 > 0.1_X || validityMeasure2 > 0.1_X)
                            alpaka::atomicExch(worker.getAccelerator(), &(requirementFlagBuff(NdVector<1>{0})), 1);
                    }

                    emissionPrefactor *= math::sqrt(3._X) / (acclib::math::Pi<scalar_X>::doubleValue);

                    scalar_X const numerator
                        = deltaComplementRatio * chi * (F1 + 3._X * delta * zq * chi / 2._X * F2);
                    scalar_X const denominator = gamma;

                    scalar_X emissionProbability = emissionPrefactor * numerator / denominator * 3._X * squaredRandom;

                    return (emissionProbability > uniformSample2) * delta;
                }
            };

            template<typename T_SrcParticleGroup, typename T_ProducedSpecies>
            struct ElectronPhotonEmission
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
                using RandomHandleFactory = acclib::random::PrngProvider<spatialDims, random::Generator>;
                using Distribution = acclib::random::distributions::Uniform<scalar_64>;
                using WorkerRandomStream = typename RandomHandleFactory::SamplerStreamType<Distribution>::type;
                WorkerRandomStream randomStream;

                using TVec = TilingDesc::TileCellSize;

                using CellValue_E = ElectricField::ValueType;
                using CellValue_B = MagneticField::ValueType;
                ACCLIB_ALIGN(electricBox, ElectricField::FieldViewType);
                ACCLIB_ALIGN(magneticBox, MagneticField::FieldViewType);
                ACCLIB_ALIGN(cachedElectricBox, DataAccessor<SharedAccessor<CellValue_E, typename BlockRegion::FullTileSize, 1>>);
                ACCLIB_ALIGN(cachedMagneticBox, DataAccessor<SharedAccessor<CellValue_B, typename BlockRegion::FullTileSize, 0>>);

                GridStore<scalar_X, 2>::FieldViewType m_synchrotronTableBuff;
                GridStore<int32_t, 1>::FieldViewType m_requirementFlagBuff;

            public:
                ElectronPhotonEmission(
                    uint32_t const currentStep,
                    GridStore<scalar_X, 2>::FieldViewType synchrotronTableBuff,
                    GridStore<int32_t, 1>::FieldViewType requirementFlagBuff)
                    : randomStream(RandomHandleFactory::makeRandomSource<Distribution>())
                    , m_synchrotronTableBuff{synchrotronTableBuff}
                    , m_requirementFlagBuff{requirementFlagBuff}
                {
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto electricField = dc.get<ElectricField>(ElectricField::getName());
                    auto magneticField = dc.get<MagneticField>(MagneticField::getName());
                    electricBox = electricField->getDeviceView();
                    magneticBox = magneticField->getDeviceView();
                }

                template<typename T_ParticleRef>
                DEVICE_INLINE void gatherFieldsAt(T_ParticleRef& particle, CellValue_E& eFieldScale, CellValue_B& bFieldScale)
                {
                    vecD_X pos = particle[position_];
                    int const cellInTileIdx = particle[cellInTile_];
                    NdVector<TVec::dim> particleCellCoord = acclib::math::linearToNdCoords(TVec::toRuntimeVector(), cellInTileIdx);
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, ElectricField> const eStagger;
                    eFieldScale = FieldGatherScheme()(cachedElectricBox.shift(particleCellCoord), pos, eStagger());
                    plasmasim::traits::FieldStagger<fields::StaggeredCell, MagneticField> const bStagger;
                    bFieldScale = FieldGatherScheme()(cachedMagneticBox.shift(particleCellCoord), pos, bStagger());
                }

                template<typename T_Executor>
                DEVICE_INLINE uint32_t spawnCount(T_Executor const& worker, PageType& electronPage, int slotIdx)
                {
                    constexpr scalar_X inverseLightSpeed = 1.0_X / sim.scaledUnits.getLightVelocity();
                    constexpr auto emittedMomentumThreshold = params::photonEnergyThreshold * inverseLightSpeed;

                    auto particle = electronPage[slotIdx];
                    CellValue_E eFieldScale;
                    CellValue_B bFieldScale;
                    gatherFieldsAt(particle, eFieldScale, bFieldScale);

                    PhotonSpectrumModel spectrumModel;
                    scalar_X emittedEnergy = spectrumModel(
                        worker,
                        bFieldScale,
                        eFieldScale,
                        particle,
                        this->randomStream(worker),
                        this->randomStream(worker),
                        m_synchrotronTableBuff,
                        m_requirementFlagBuff);

                    vec3_X const emittedMomentum = particle[momentum_] * emittedEnergy * inverseLightSpeed;

                    m_emittedMomentum = emittedMomentum;

                    return (acclib::math::euclideanNorm(emittedMomentum) > emittedMomentumThreshold);
                }

                template<typename T_Executor>
                DEVICE_INLINE void collectiveFillCache(T_Executor const& worker, NdVector<spatialDims> const& blockOriginCell)
                {
                    cachedMagneticBox = CachedAccessor::create<0, CellValue_B>(worker, BlockRegion());
                    cachedElectricBox = CachedAccessor::create<1, CellValue_E>(worker, BlockRegion());

                    acclib::math::operation::Assign assign;
                    auto const loadTile = [&](auto& cache, auto& fieldView)
                    {
                        auto blockView = fieldView.shift(blockOriginCell);
                        makeLockstepCellLoop<BlockRegion>()(worker, assign, cache, blockView);
                    };
                    loadTile(cachedMagneticBox, magneticBox);
                    loadTile(cachedElectricBox, electricBox);

                    worker.sync();
                }

                HOST_DEVICE_INLINE static auto randomStateIndex(
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)
                {
                    auto numRandomStatesPerTile = NdVector<spatialDims>::create(1);
                    numRandomStatesPerTile.x() = PageType::pageCapacity;
                    auto stateIndex = localTileOffset * numRandomStatesPerTile;
                    stateIndex.x() += static_cast<int>(randomSlotIdx);
                    return stateIndex;
                }

                template<typename T_Executor>
                DEVICE_INLINE void init(
                    T_Executor const&,
                    NdVector<spatialDims> const& localTileOffset,
                    uint32_t const randomSlotIdx)

                {
                    this->randomStream.init(randomStateIndex(localTileOffset, randomSlotIdx));
                }

                template<typename T_sourceElectron, typename T_createdPhoton, typename T_Executor>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    IdCounter& idCounter,
                    T_sourceElectron& sourceElectron,
                    T_createdPhoton& createdPhoton)
                {
                    namespace particleOps = acclib::particles::operations;

                    auto const deriveFromSource = [&]()
                    {
                        createdPhoton[multiplicityTag_] = 1u;
                        auto photonCopyNoMomentum
                            = particleOps::withoutAttributes<acclib::mp_list<multiplicityTag, momentum>>(createdPhoton);
                        photonCopyNoMomentum.derive(worker, idCounter, sourceElectron);
                    };

                    deriveFromSource();
                    applyEmittedMomentum(sourceElectron, createdPhoton);
                }

                template<typename T_sourceElectron, typename T_createdPhoton>
                DEVICE_INLINE void applyEmittedMomentum(T_sourceElectron& sourceElectron, T_createdPhoton& createdPhoton) const
                {
                    vec3_X const photonMomentum = m_emittedMomentum;
                    createdPhoton[momentum_] = photonMomentum;
                    if constexpr(params::RecoilEnabled)
                        sourceElectron[momentum_] -= photonMomentum;
                }

            private:
                vec3_X m_emittedMomentum;

            };
        }
    }
}
