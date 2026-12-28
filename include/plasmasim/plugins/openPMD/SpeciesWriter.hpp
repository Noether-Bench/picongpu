
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/particles/traits/GetShape.hpp"
#    include "plasmasim/particles/traits/SpeciesFlagLabel.hpp"
#    include "plasmasim/plugins/IMappedPlugin.hpp"
#    include "plasmasim/plugins/kernel/SpeciesFilteredCopy_kernel.hpp"
#    include "plasmasim/plugins/openPMD/unitDimMapping.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/plugins/openPMD/writer/ParticleRecordWriter.hpp"
#    include "plasmasim/plugins/openPMD/writer/misc.hpp"
#    include "plasmasim/plugins/output/SpeciesChargeMassGetters.hpp"
#    include "plasmasim/plugins/output/SpeciesIoCommon.hpp"

#    include <acclib/assert.hpp>
#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/eventHub/events/kernelEventHooks.hpp>
#    include <acclib/mappings/kernel/AreaTiling.hpp>
#    include <acclib/mappings/kernel/RangeTiling.hpp>
#    include <acclib/memory/buffers/GridStore.hpp>
#    include <acclib/meta/conversion/ListOfTypes.hpp>
#    include <acclib/meta/conversion/DropFromList.hpp>
#    include <acclib/particles/SpeciesDescription.hpp>
#    include <acclib/particles/memory/buffers/HeapMirrorBuffer.hpp>
#    include <acclib/particles/memory/frames/ParticleBatch.hpp>
#    include <acclib/particles/operations/CopyFilteredPages.hpp>
#    include <acclib/particles/particleSelector/PredicateFactory.hpp>
#    include <acclib/particles/particleSelector/PositionPredicate.hpp>

#    include <boost/mpl/placeholders.hpp>

#    include <algorithm>
#    include <type_traits>
#    include <vector>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;

        template<typename SpeciesScratch, typename Filter, typename ParticleSelector, typename T_OriginShift>
        struct DumpContextBundle
        {
            using ResolvedSpecies = SpeciesScratch;
            acclib::DatasetRegistry& dc;
            WriterThreadState& params;
            SpeciesScratch& speciesScratch;
            Filter& filter;
            ParticleSelector& particleSelector;
            T_OriginShift& particleToGlobalShift;
            uint64_t particleTotal;

            DumpContextBundle(
                acclib::DatasetRegistry& c_connector,
                WriterThreadState& c_threadCfg,
                SpeciesScratch& c_speciesScratch,
                Filter& c_selectFilter,
                ParticleSelector& c_particleSelector,
                T_OriginShift& c_particleToGlobalShift,
                uint64_t c_totalParticleCount)
                : dc(c_connector)
                , params(c_threadCfg)
                , speciesScratch(c_speciesScratch)
                , filter(c_selectFilter)
                , particleSelector(c_particleSelector)
                , particleToGlobalShift(c_particleToGlobalShift)
                , particleTotal(c_totalParticleCount)
            {
            }
        };

        template<typename T_ParticleLayout, typename DumpContext>
        struct Strategy
        {
            using PageType = ParticleBatch<VectorBoxFactory, T_ParticleLayout>;
            using BufferType = ParticleBatch<AlpakaBufferFactory, T_ParticleLayout>;

            BufferType buffers;
            PageType frame;

            virtual PageType malloc(std::string name, unsigned64_cu const localParticleCount) = 0;

            virtual void prepare(
                uint32_t const currentStep,
                std::string name,
                DumpContext,
                DumpChunkSpec const& chunkSpec)
                = 0;

            virtual ~Strategy() = default;
        };

        template<typename T_ParticleLayout, typename DumpContext>
        struct AdiosParticleWriter : Strategy<T_ParticleLayout, DumpContext>
        {
            using PageType = typename Strategy<T_ParticleLayout, DumpContext>::PageType;

            PageType malloc(std::string name, unsigned64_cu const localParticleCount) override
            {
                log<codeLog::FILE_IO>("openPMD:   (begin) malloc host memory: %1%") % name;
                meta::IndexSweep<typename T_ParticleLayout::AttributeTypeList, AllocHostMemory<boost::mpl::_1>>
                    hostAllocator;
                hostAllocator(this->buffers, this->frame, localParticleCount);
                log<codeLog::FILE_IO>("openPMD:   ( end ) malloc host memory: %1%") % name;
                return this->frame;
            }

            void prepare(
                uint32_t const currentStep,
                std::string name,
                DumpContext rp,
                DumpChunkSpec const& chunkSpec) override
            {
                log<codeLog::FILE_IO>("openPMD:   (begin) copy particle host (with hierarchy) to "
                                          "host (without hierarchy): %1%")
                    % name;

                int processedCount = 0;
                auto const areaTiler = makeAreaTiler<INNER + OUTER>(*(rp.params.cellSetup));
                auto rangeTiler = makeRangeTiler(areaTiler, chunkSpec.beginTileCellIdx, chunkSpec.endTileCellIdx);

                acclib::particles::operations::CopyFilteredPages concatListOfPages{};

#    if (ALPAKA_ACC_GPU_CUDA_ENABLED || ALPAKA_ACC_GPU_HIP_ENABLED)
                auto heapAllocBuffer
                    = rp.dc.template get<HeapMirrorBuffer<DeviceMemoryPool>>(HeapMirrorBuffer<DeviceMemoryPool>::getName());
                auto speciesBox = rp.speciesScratch->getHostPtclBox(heapAllocBuffer->getOffset());
#    else
                auto speciesBox = rp.speciesScratch->getDevicePtclBox();
                eventHub::beginOperation(IJob::TASK_CPU);

#    endif
                concatListOfPages(
                    processedCount,
                    this->frame,
                    speciesBox,
                    rp.filter,
                    rp.particleToGlobalShift,
                    gridPositionCells_,
                    rangeTiler,
                    rp.particleSelector);

                ACCLIB_VERIFY((unsigned64_cu) processedCount == chunkSpec.chunkParticleTotal);
            }
        };

        template<typename T_ParticleLayout, typename DumpContext>
        struct Hdf5ParticleWriter : Strategy<T_ParticleLayout, DumpContext>
        {
            using PageType = typename Strategy<T_ParticleLayout, DumpContext>::PageType;

            PageType malloc(std::string name, unsigned64_cu const localParticleCount) override
            {
                log<codeLog::FILE_IO>("openPMD:  (begin) malloc mapped memory: %1%") % name;
                meta::IndexSweep<typename T_ParticleLayout::AttributeTypeList, AllocMappedMemory<boost::mpl::_1>>
                    hostAllocator;
                hostAllocator(this->buffers, this->frame, localParticleCount);
                log<codeLog::FILE_IO>("openPMD:  ( end ) malloc mapped memory: %1%") % name;
                return this->frame;
            }

            void prepare(uint32_t currentStep, std::string name, DumpContext rp, DumpChunkSpec const& chunkSpec)
                override
            {
                log<codeLog::FILE_IO>("openPMD:  (begin) copy particle to host: %1%") % name;

                GridStore<int, AXES1> countBuffer(NdVector<AXES1>(1));
                auto const areaTiler = makeAreaTiler<INNER + OUTER>(*(rp.params.cellSetup));
                auto rangeTiler = makeRangeTiler(areaTiler, chunkSpec.beginTileCellIdx, chunkSpec.endTileCellIdx);

                ACCLIB_LOCKSTEP_KERNEL(SpeciesFilteredCopy{})
                    .config(rangeTiler.launchGridExtent(), *rp.speciesScratch)(
                        countBuffer.getDeviceStore().data(),
                        this->frame,
                        rp.speciesScratch->getDevicePtclBox(),
                        rp.filter,
                        rp.particleToGlobalShift,
                        gridPositionCells_,
                        rangeTiler,
                        rp.particleSelector);
                countBuffer.downloadToHost();
                log<codeLog::FILE_IO>("openPMD:  ( end ) copy particle to host: %1%") % name;
                eventHub::currentTransactionEvent().awaitTaskDone();
                log<codeLog::FILE_IO>("openPMD:  all events are finished: %1%") % name;

                ACCLIB_VERIFY((uint64_t) countBuffer.getHostStore().getAccessor()[0] == chunkSpec.chunkParticleTotal);
            }
        };

        template<typename T_ParticleGroupFilter, typename T_ParticleGroup = T_ParticleGroupFilter>
        struct SpeciesWriter
        {
        public:
            using CurrentSpecies = typename T_ParticleGroupFilter::Species;
            using PageType = typename CurrentSpecies::PageType;
            using SpeciesDescription = typename PageType::SpeciesDescription;
            using ParticleFieldTypes = typename PageType::AttributeTypeList;

            using FieldsToDrop = acclib::mp_list<multiplicityTag, cellInTile>;
            using PersistentFieldTypes = typename DropFromList<ParticleFieldTypes, FieldsToDrop>::type;

            using OutputFieldTypes = MakeList_t<PersistentFieldTypes, gridPositionCells>;

            using OutputParticleLayout =
                typename ReplaceAttributeTypeList<SpeciesDescription, OutputFieldTypes>::type;

            void applyRecordAttributes(::openPMD::ParticleSpecies& record, uint64_t const particleTotal)
            {
                scalar_64 const shapeValue(plasmasim::traits::GetShape<CurrentSpecies>::type::depositShapeOrder);
                record.setAttribute("shapeValue", shapeValue);

                traits::SpeciesFlagLabel<CurrentSpecies, current<>> depositionSchemeGetter;
                std::string const depositionScheme(depositionSchemeGetter());
                record.setAttribute("depositionScheme", depositionScheme.c_str());

                traits::SpeciesFlagLabel<CurrentSpecies, particleMover<>> pusherSchemeGetter;
                std::string const pusherScheme(pusherSchemeGetter());
                record.setAttribute("pusherScheme", pusherScheme.c_str());

                traits::SpeciesFlagLabel<CurrentSpecies, interpolation<>> interpolationSchemeGetter;
                std::string const interpolationScheme(interpolationSchemeGetter());
                record.setAttribute("interpolationScheme", interpolationScheme.c_str());

                std::string const smoothingMode("none");
                record.setAttribute("smoothingMode", smoothingMode.c_str());


                ::openPMD::Datatype dataType = ::openPMD::Datatype::DOUBLE;
                ::openPMD::Extent extent = {particleTotal};
                ::openPMD::Dataset particleDataset = ::openPMD::Dataset(dataType, extent);

                plugins::output::MassRatioOrZero<PageType> const massGetter;
                if(massGetter.massRatioPresent)
                {
                    scalar_64 const mass(massGetter());
                    auto& massEntry = record["mass"];
                    massEntry.resetDataset(particleDataset);
                    massEntry.makeConstant(mass);

                    auto unitDimMap = makeUnitDimMap(massGetter.dimension());
                    massEntry.setUnitDimension(unitDimMap);
                    massEntry.setUnitSI(::plasmasim::sim.unit.mass());
                    massEntry.setAttribute("perMacroParticleFlag", int32_t(false));
                    massEntry.setAttribute("weightExponent", scalar_64(1.0));
                    massEntry.setAttribute("timeOffset", scalar_64(0.0));
                }

                using carriesBoundElectrons = typename acclib::traits::TagPresence<PageType, heldElectrons>::type;
                plugins::output::ChargeRatioOrZero<PageType> const chargeGetter;
                if(!carriesBoundElectrons::value && chargeGetter.chargeRatioPresent)
                {
                    scalar_64 const charge(chargeGetter());
                    auto& chargeEntry = record["charge"];
                    chargeEntry.resetDataset(particleDataset);
                    chargeEntry.makeConstant(charge);

                    auto unitDimMap = makeUnitDimMap(chargeGetter.dimension());
                    chargeEntry.setUnitDimension(unitDimMap);
                    chargeEntry.setUnitSI(::plasmasim::sim.unit.charge());
                    chargeEntry.setAttribute("perMacroParticleFlag", int32_t(false));
                    chargeEntry.setAttribute("weightExponent", scalar_64(1.0));
                    chargeEntry.setAttribute("timeOffset", scalar_64(0.0));
                }
            }

            HOST_INLINE void operator()(
                WriterThreadState* params,
                uint32_t const currentStep,
                NdVector<spatialDims> const particleToGlobalShift)
            {
                log<codeLog::FILE_IO>("openPMD: (begin) write species: %1%") % T_ParticleGroupFilter::getName();
                params->m_timeMarks.now<std::chrono::milliseconds>(
                    "Begin write species " + T_ParticleGroupFilter::getName());

                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                uint64_t procCount = gc.getWorldSize();
                uint64_t procIndex = gc.getRankInWorld();
                auto speciesScratch = dc.get<CurrentSpecies>(CurrentSpecies::PageType::getName());
                std::string const speciesGroupKey(T_ParticleGroup::getName());

                ::openPMD::Series& series = *params->activeSeries;
                ::openPMD::Iteration iteration = series.writeIterations()[currentStep];

                auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                particles::filter::OneInputInterface<typename T_ParticleGroupFilter::Filter::template apply<CurrentSpecies>::type>
                    particleSelector(currentStep, globalIdSource->getDeviceCounter());
                using positionFilterList = acclib::mp_list<typename GetPositionPredicate<spatialDims>::type>;
                using PositionFilterType = typename PredicateFactory<positionFilterList>::PredicateType;
                PositionFilterType filter;
                filter.setWindowBounds(params->windowOriginInDomain, params->window.localDimensions.size);

                uint64_t localParticleCount = 0;
                uint64_t particleTotal = 0;
                uint64_t localParticleBase = 0;
                ::openPMD::ParticleSpecies& particleSpecies = iteration.particles[speciesGroupKey];

                {
                    using DumpContext_T = DumpContextBundle<
                        decltype(speciesScratch),
                        decltype(filter),
                        decltype(particleSelector),
                        NdVector<spatialDims> const>;

                    using SelectedIoWriter = Strategy<OutputParticleLayout, DumpContext_T>;
                    std::unique_ptr<SelectedIoWriter> strategy;

                    switch(params->strategy)
                    {
                    case SpeciesWriteMode::ADIOS:
                        {
                            using type = AdiosParticleWriter<OutputParticleLayout, DumpContext_T>;
                            strategy = std::unique_ptr<SelectedIoWriter>(dynamic_cast<SelectedIoWriter*>(new type));
                            break;
                        }
                    case SpeciesWriteMode::HDF5:
                        {
                            using type = Hdf5ParticleWriter<OutputParticleLayout, DumpContext_T>;
                            strategy = std::unique_ptr<SelectedIoWriter>(dynamic_cast<SelectedIoWriter*>(new type));
                            break;
                        }
                    }

                    constexpr size_t particleByteSize = SelectedIoWriter::PageType::ParticleRef::byteFootprint();
                    ParticleIoChunkPlan ioChunkPlan
                        = createTileCellRangeChunks(params, speciesScratch, particleSelector, particleByteSize);
                    uint64_t const requiredWriteRounds = ioChunkPlan.ranges.size();

                    log<codeLog::FILE_IO>(
                        "openPMD: species '%1%': particles=%2% in %3% chunks, largest data chunk size %4% byte")
                        % T_ParticleGroupFilter::getName() % ioChunkPlan.summedParticleCount % requiredWriteRounds
                        % (ioChunkPlan.maxChunkParticles * particleByteSize);

                    localParticleCount = ioChunkPlan.summedParticleCount;
                    std::vector<uint64_t> perRankParticleCounts(procCount);

                    eventHub::currentTransactionEvent().awaitTaskDone();
                    REQUIRE_MPI_SUCCESS(MPI_Allgather(
                        &localParticleCount,
                        1,
                        MPI_UNSIGNED_LONG_LONG,
                        perRankParticleCounts.data(),
                        1,
                        MPI_UNSIGNED_LONG_LONG,
                        gc.getCommLink().getCartComm()));

                    for(uint64_t i = 0; i < procCount; ++i)
                    {
                        particleTotal += perRankParticleCounts[i];
                        if(i < procIndex)
                            localParticleBase += perRankParticleCounts[i];
                    }

                    std::vector<uint64_t> numRounds(procCount);

                    REQUIRE_MPI_SUCCESS(MPI_Allgather(
                        &requiredWriteRounds,
                        1,
                        MPI_UNSIGNED_LONG_LONG,
                        numRounds.data(),
                        1,
                        MPI_UNSIGNED_LONG_LONG,
                        gc.getCommLink().getCartComm()));

                    uint64_t globalNumWriteRounds = requiredWriteRounds;
                    for(uint64_t i = 0; i < procCount; ++i)
                        globalNumWriteRounds = std::max(globalNumWriteRounds, numRounds[i]);


                    log<codeLog::FILE_IO>(
                        "openPMD: species '%1%': global particle count=%2%, number of dumping iterations=%3%")
                        % T_ParticleGroupFilter::getName() % particleTotal % globalNumWriteRounds;

                    auto hostPage = strategy->malloc(T_ParticleGroupFilter::getName(), ioChunkPlan.maxChunkParticles);

                    {
                        meta::IndexSweep<
                            typename OutputParticleLayout::AttributeTypeList,
                            openPMD::InitRecordDataset<boost::mpl::_1>>
                            initEachAttribute;
                        initEachAttribute(params, particleSpecies, particleTotal);
                    }

                    size_t roundOffset = 0u;

                    uint64_t writeRoundIndex = 0u;
                    do
                    {
                        DumpChunkSpec chunk;
                        if(writeRoundIndex < ioChunkPlan.ranges.size())
                        {
                            chunk = ioChunkPlan.ranges[writeRoundIndex];
                        }

                        DumpContext_T dumpArgs(
                            dc,
                            *params,
                            speciesScratch,
                            filter,
                            particleSelector,
                            particleToGlobalShift,
                            particleTotal);

                        if(chunk.chunkParticleTotal > 0)
                        {
                            strategy->prepare(currentStep, T_ParticleGroupFilter::getName(), dumpArgs, chunk);
                        }
                        log<codeLog::FILE_IO>("openPMD: (begin) write particle records for %1%, dumping round %2%")
                            % T_ParticleGroupFilter::getName() % writeRoundIndex;

                        std::stringstream description;
                        description << "\tslice " << writeRoundIndex << " prepare";
                        params->m_timeMarks.now<std::chrono::milliseconds>(description.str());

                        size_t bytesStored = 0;

                        meta::IndexSweep<
                            typename OutputParticleLayout::AttributeTypeList,
                            openPMD::ParticleRecordWriter<boost::mpl::_1>>
                            emitEachAttribute;
                        emitEachAttribute(
                            params,
                            hostPage,
                            particleSpecies,
                            chunk.chunkParticleTotal,
                            particleTotal,
                            localParticleBase + roundOffset,
                            bytesStored);

                        description = std::stringstream();
                        description << ": " << bytesStored << " bytes for " << chunk.chunkParticleTotal
                                    << " particles from offset " << (localParticleBase + roundOffset);
                        params->m_timeMarks.append(description.str());

                        log<codeLog::FILE_IO>("openPMD: flush particle records for %1%, dumping round %2%")
                            % T_ParticleGroupFilter::getName() % writeRoundIndex;

                        eventHub::currentTransactionEvent().awaitTaskDone();
                        params->m_timeMarks.now<std::chrono::milliseconds>(
                            "\tslice " + std::to_string(writeRoundIndex) + " flush");
                        params->activeSeries->flush(FlushTargetConfig::Disk);
                        params->m_timeMarks.now<std::chrono::milliseconds>(
                            "\tslice " + std::to_string(writeRoundIndex) + " end");


                        log<codeLog::FILE_IO>("openPMD: (end) write particle records for %1%, dumping round %2%")
                            % T_ParticleGroupFilter::getName() % writeRoundIndex;

                        roundOffset += chunk.chunkParticleTotal;
                        ++writeRoundIndex;
                    } while(writeRoundIndex < globalNumWriteRounds);
                }

                log<codeLog::FILE_IO>("openPMD: ( end ) writing species: %1%") % T_ParticleGroupFilter::getName();

                log<codeLog::FILE_IO>("openPMD: (begin) writing particle patches for %1%")
                    % T_ParticleGroupFilter::getName();
                {
                    using index_t = uint64_t;
                    ::openPMD::Datatype const datatype = ::openPMD::determineDatatype<index_t>();
                    ::openPMD::Dataset ds(datatype, {procCount});

                    ::openPMD::ParticlePatches particlePatches = particleSpecies.particlePatches;
                    ::openPMD::PatchRecordComponent numPtcls = particlePatches["numPtcls"];
                    ::openPMD::PatchRecordComponent particleStartIndex = particlePatches["particleStartIndex"];

                    numPtcls.resetDataset(ds);
                    particleStartIndex.resetDataset(ds);

                    numPtcls.store<index_t>(procIndex, localParticleCount);
                    particleStartIndex.store<index_t>(procIndex, localParticleBase);

                    ::openPMD::PatchRecord offset = particlePatches["offset"];
                    ::openPMD::PatchRecord extent = particlePatches["extent"];
                    auto const patchSpan = params->window.localDimensions.size;

                    for(size_t d = 0; d < spatialDims; ++d)
                    {
                        ::openPMD::PatchRecordComponent origin_x = offset[component_names[d]];
                        ::openPMD::PatchRecordComponent span_x = extent[component_names[d]];
                        origin_x.resetDataset(ds);
                        span_x.resetDataset(ds);

                        auto const patchOriginGlobal
                            = particleToGlobalShift[d] + params->windowOriginInDomain[d];
                        origin_x.store<index_t>(procIndex, patchOriginGlobal);
                        span_x.store<index_t>(procIndex, patchSpan[d]);
                    }

                    applyRecordAttributes(particleSpecies, particleTotal);
                    params->m_timeMarks.now<std::chrono::milliseconds>(
                        "\tFlush species " + T_ParticleGroupFilter::getName());
                    params->activeSeries->flush(FlushTargetConfig::Buffer);
                    params->m_timeMarks.now<std::chrono::milliseconds>("\tFinished flush species");
                }

                log<codeLog::FILE_IO>("openPMD: ( end ) writing particle patches for %1%")
                    % T_ParticleGroupFilter::getName();
            }
        };


    }
}

#endif
