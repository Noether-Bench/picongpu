
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/plugins/IMappedPlugin.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/plugins/openPMD/restart/ParticleAttributeReader.hpp"
#    include "plasmasim/plugins/output/SpeciesIoCommon.hpp"

#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/workerTeam/IndexSweep.hpp>
#    include <acclib/meta/conversion/ListOfTypes.hpp>
#    include <acclib/meta/conversion/DropFromList.hpp>
#    include <acclib/particles/SpeciesDescription.hpp>
#    include <acclib/particles/operations/splitIntoPages_kernel.hpp>

#    include <boost/mpl/placeholders.hpp>

#    include <algorithm>
#    include <cassert>
#    include <stdexcept>
#    include <utility>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;

        template<typename T_TagKey>
        struct CompactKeptParticles
        {
            template<typename PageType, typename PredicateType>
            HOST_INLINE void operator()(
                PageType& frame,
                PredicateType const& filter,
                uint64_t const batchParticleCount,
                BufferIndexType& dstParticleIdx,
                char const dropMarker)
            {
                using Identifier = T_TagKey;
                using ValueType = typename acclib::traits::AliasUnwrap<Identifier>::type::type;
                using ScalarElementType = typename ComponentElementType<ValueType>::type;

                ValueType* attributeStartPtr = frame.getTagData(Identifier()).dataPointer();

                dstParticleIdx = 0;
                for(BufferIndexType loadedParticleSlot = 0; loadedParticleSlot < batchParticleCount; ++loadedParticleSlot)
                {
                    if(filter[loadedParticleSlot] == dropMarker)
                    {
                        continue;
                    }
                    attributeStartPtr[dstParticleIdx++] = attributeStartPtr[loadedParticleSlot];
                }
            }
        };

        struct SelectParticlesKernel
        {
            template<typename T_Executor, typename PageType, typename PredicateType>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                PageType&& loadedBatch,
                BufferIndexType size,
                NdVector<spatialDims> patchOrigin,
                NdVector<spatialDims> patchUpperBound,
                char const keepMarker,
                char const dropMarker,
                PredicateType&& keepMask) const
            {
                constexpr uint32_t blockDomainSize = T_Executor::blockDomainSize();
                auto dataBlockTotal = (size + blockDomainSize - 1u) / blockDomainSize;
                auto position_ = loadedBatch.getTagData(position()).dataPointer();
                auto positionOffset = loadedBatch.getTagData(gridPositionCells()).dataPointer();

                for(uint32_t loadBlockIdx = worker.blockDomainLinearIndex(); loadBlockIdx < dataBlockTotal;
                    loadBlockIdx += worker.gridDomainBlockCount())
                {
                    auto blockFirstIndex = loadBlockIdx * blockDomainSize;
                    auto visitPtcls = acclib::workerTeam::makeIndexSweep(worker);
                    visitPtcls(
                        [&](uint32_t const indexInBlock)
                        {
                            auto idx = blockFirstIndex + indexInBlock;
                            if(idx < size)
                            {
                                auto& particleCoords = position_[idx];
                                auto& cellOffsetVec = positionOffset[idx];
                                char keepFlag = keepMarker;
                                for(size_t d = 0; d < spatialDims; ++d)
                                {
                                    auto p = particleCoords[d];
                                    signed long long o = cellOffsetVec[d];
                                    signed long long patch_lower = patchOrigin[d];
                                    signed long long patch_upper = patchUpperBound[d];
                                    if(p < patch_lower - o || p >= patch_upper - o)
                                    {
                                        keepFlag = dropMarker;
                                        break;
                                    }
                                }
                                keepMask[idx] = keepFlag;
                            }
                        });
                }
            }
        };

        template<typename T_ParticleGroup>
        struct RestartSpeciesLoader
        {
        public:
            using CurrentSpecies = T_ParticleGroup;
            using PageType = typename CurrentSpecies::PageType;
            using SpeciesDescription = typename PageType::SpeciesDescription;
            using ParticleFieldTypes = typename PageType::AttributeTypeList;


            using FieldsToDrop = acclib::mp_list<multiplicityTag, cellInTile>;
            using PersistentFieldTypes = typename DropFromList<ParticleFieldTypes, FieldsToDrop>::type;

            using OutputFieldTypes = MakeList_t<PersistentFieldTypes, gridPositionCells>;

            using OutputParticleLayout =
                typename ReplaceAttributeTypeList<SpeciesDescription, OutputFieldTypes>::type;

            struct SpeciesLoadJob
            {
                using PageType = ParticleBatch<VectorBoxFactory, OutputParticleLayout>;
                using BufferType = ParticleBatch<AlpakaBufferFactory, OutputParticleLayout>;

                std::string const& leavingSpecies;
                ::openPMD::ParticleSpecies const& particleSpecies;
                std::shared_ptr<CurrentSpecies> const& speciesScratch;
                uint64_t* patchParticleCounts;
                uint64_t* patchParticleOffsets;
                NdVector<spatialDims> const& localToGlobalCellOffset;
                uint32_t restoreChunkSize;

                auto particleCountAndBatchSize(std::deque<size_t> const& matches) const -> std::pair<uint64_t, uint64_t>
                {
                    uint64_t summedParticleCount = std::transform_reduce(
                        matches.begin(),
                        matches.end(),
                        0,
                          [](uint64_t left, uint64_t right) { return left + right; },
                          [this](size_t patchOrdinal) { return patchParticleCounts[patchOrdinal]; });
                    uint64_t batchCapacity = std::min(static_cast<uint64_t>(restoreChunkSize), summedParticleCount);
                    return std::make_pair(summedParticleCount, batchCapacity);
                }

                template<typename Functor>
                void loadPatchSet(
                    std::deque<size_t> const& matches,
                    WriterThreadState* threadState,
                    uint64_t summedParticleCount,
                    uint64_t batchCapacity,
                    Functor&& perPatchAction) const
                {
                    BufferType buffers;
                    PageType mappedPage;
                    log<codeLog::FILE_IO>("openPMD: malloc mapped memory: %1%") % leavingSpecies;
                    meta::IndexSweep<typename OutputParticleLayout::AttributeTypeList, AllocMappedMemory<boost::mpl::_1>>
                        hostAllocator;
                    hostAllocator(buffers, mappedPage, batchCapacity);

                    for(size_t const patchOrdinal : matches)
                    {
                        uint64_t roundOffset = patchParticleOffsets[patchOrdinal];
                        uint64_t numPtcls = patchParticleCounts[patchOrdinal];

                        log<codeLog::FILE_IO>("openPMD: Loading %1% particles from offset %2%")
                            % (long long unsigned) summedParticleCount % (long long unsigned) roundOffset;


                        uint32_t const loadBatchCount
                            = batchCapacity == 0u ? 0u : alpaka::core::divCeil(numPtcls, batchCapacity);

                        for(uint64_t batchIndex = 0u; batchIndex < loadBatchCount; ++batchIndex)
                        {
                            auto batchStartParticle = roundOffset + batchIndex * batchCapacity;
                            auto remainingParticles = numPtcls - batchIndex * batchCapacity;

                            auto batchParticleCount = std::min(remainingParticles, batchCapacity);

                            log<codeLog::FILE_IO>("openPMD: (begin) load species %1% round: %2%/%3%") % leavingSpecies
                                % (batchIndex + 1) % loadBatchCount;
                            if(batchParticleCount != 0)
                            {
                                std::forward<Functor>(perPatchAction)(
                                    batchIndex,
                                    batchParticleCount,
                                    mappedPage,
                                    batchStartParticle);
                            }
                            log<codeLog::FILE_IO>("openPMD: ( end ) load species %1% round: %2%/%3%") % leavingSpecies
                                % (batchIndex + 1) % loadBatchCount;
                        }
                    }
                }

                void loadContainedPatches(std::deque<size_t> const& containedPatches, WriterThreadState* threadState) const
                {
                    auto [summedParticleCount, batchCapacity] = particleCountAndBatchSize(containedPatches);
                    loadPatchSet(
                        containedPatches,
                        threadState,
                        summedParticleCount,
                        batchCapacity,
                        [this, threadState](
                            uint64_t batchIndex,
                            uint64_t batchParticleCount,
                            PageType& mappedPage,
                            uint64_t batchStartParticle)
                        {
                            meta::IndexSweep<
                                typename OutputParticleLayout::AttributeTypeList,
                                ParticleAttributeReader<boost::mpl::_1>>
                                attributeLoader;
                            attributeLoader(
                                threadState,
                                mappedPage,
                                particleSpecies,
                                batchStartParticle,
                                batchParticleCount);

                            acclib::particles::operations::splitIntoListOfPages(
                                *speciesScratch,
                                mappedPage,
                                batchParticleCount,
                                localToGlobalCellOffset,
                                gridPositionCells_,
                                *threadState->cellSetup,
                                codeLog::FILE_IO());
                        });
                }

                void loadOverlappingPatches(std::deque<size_t> const& overlappingPatches, WriterThreadState* threadState) const
                {
                    auto [summedParticleCount, batchCapacity] = particleCountAndBatchSize(overlappingPatches);

                    GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    acclib::Selection<spatialDims> const ownedDomain = gridPartition.getLocalRegion();
                    acclib::Selection<spatialDims> const whole_domain = gridPartition.getGlobalRegion();
                    NdVector<spatialDims> localToGlobalShift(ownedDomain.offset + whole_domain.offset);

                    NdVector<spatialDims> const patchOrigin
                        = localToGlobalShift + threadState->windowOriginInDomain;
                    NdVector<spatialDims> const patchSpan = threadState->window.localDimensions.size;
                    NdVector<spatialDims> const patchUpperBound = patchOrigin + patchSpan;

                    constexpr bool mappedMemoryAvailable
                        = alpaka::hasMappedBufSupport<::alpaka::Platform<acclib::AcceleratorDevice>>;
                    ACCLIB_VERIFY_MSG(mappedMemoryAvailable, "Device must support mapped memory!");
                    auto filter = alpaka::allocMappedBuf<char, BufferIndexType>(
                        manager::Device<CpuDevice>::get().current(),
                        manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                        MemSpace<AXES1>(batchCapacity).toMemoryIndexVec());

                    loadPatchSet(
                        overlappingPatches,
                        threadState,
                        summedParticleCount,
                        batchCapacity,
                        [this, threadState, &filter, &patchOrigin, &patchSpan, &patchUpperBound](
                            uint64_t batchIndex,
                            uint64_t batchParticleCount,
                            PageType& mappedPage,
                            uint64_t batchStartParticle)
                        {
                            meta::IndexSweep<
                                typename OutputParticleLayout::AttributeTypeList,
                                ParticleAttributeReader<boost::mpl::_1>>
                                attributeLoader;
                            attributeLoader(
                                threadState,
                                mappedPage,
                                particleSpecies,
                                batchStartParticle,
                                batchParticleCount);

                            constexpr char keepMarker{1}, dropMarker{0};
                            ACCLIB_LOCKSTEP_KERNEL(SelectParticlesKernel{})
                                .config<AXES1>(acclib::math::Vector{batchParticleCount})(
                                    mappedPage,
                                    batchParticleCount,
                                    patchOrigin,
                                    patchUpperBound,
                                    keepMarker,
                                    dropMarker,
                                    alpaka::getPtrNative(filter));
                            eventHub::currentTransactionEvent().awaitTaskDone();

                            BufferIndexType keptParticleCount = 0;
                            meta::IndexSweep<
                                typename OutputParticleLayout::AttributeTypeList,
                                CompactKeptParticles<boost::mpl::_1>>
                                compactKeptParticles;
                            compactKeptParticles(
                                mappedPage,
                                filter,
                                batchParticleCount,
                                keptParticleCount,
                                dropMarker);

                            log<codeLog::FILE_IO>(
                                "openPMD: Keeping %1% of the current batch's %2% particles after filtering.")
                                % keptParticleCount % batchParticleCount;

                            if(keptParticleCount > 0)
                            {
                                acclib::particles::operations::splitIntoListOfPages(
                                    *speciesScratch,
                                    mappedPage,
                                    keptParticleCount,
                                    localToGlobalCellOffset,
                                    gridPositionCells_,
                                    *threadState->cellSetup,
                                    codeLog::FILE_IO());
                            }
                        });
                }
            };

            HOST_INLINE void operator()(WriterThreadState* params, uint32_t const currentStep, uint32_t const restoreChunkSize)
            {
                std::string const leavingSpecies = PageType::getName();
                log<codeLog::FILE_IO>("openPMD: (begin) load species: %1%") % leavingSpecies;
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

                ::openPMD::Series& series = *params->activeSeries;
                ::openPMD::Container<::openPMD::ParticleSpecies>& particles
                    = series.iterations[currentStep].open().particles;
                ::openPMD::ParticleSpecies particleSpecies = particles[leavingSpecies];

                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                NdVector<spatialDims> localToGlobalCellOffset
                    = gridPartition.getLocalRegion().offset + gridPartition.getGlobalRegion().offset;

                auto speciesScratch = dc.get<CurrentSpecies>(PageType::getName());

                eventHub::currentTransactionEvent().awaitTaskDone();

                auto [containedPatches, overlappingPatches] = classifyPatches(params, particleSpecies);

                std::shared_ptr<uint64_t> particleCountHandle
                    = particleSpecies.particlePatches["numPtcls"].load<uint64_t>();
                std::shared_ptr<uint64_t> particleOffsetHandle
                    = particleSpecies.particlePatches["particleStartIndex"].load<uint64_t>();
                particles.seriesFlush();
                uint64_t* patchParticleCounts = particleCountHandle.get();
                uint64_t* patchParticleOffsets = particleOffsetHandle.get();

                SpeciesLoadJob lp{
                    leavingSpecies,
                    particleSpecies,
                    speciesScratch,
                    patchParticleCounts,
                    patchParticleOffsets,
                    localToGlobalCellOffset,
                    restoreChunkSize};
                lp.loadContainedPatches(containedPatches, params);
                lp.loadOverlappingPatches(overlappingPatches, params);

                log<codeLog::FILE_IO>("openPMD: ( end ) load species: %1%") % leavingSpecies;
            }

        private:
            static std::pair<NdVector<spatialDims>, NdVector<spatialDims>> overlapRegion(
                NdVector<spatialDims> const& o1,
                NdVector<spatialDims> const& e1,
                NdVector<spatialDims> const& o2,
                NdVector<spatialDims> const& e2)
            {
                auto u1 = o1 + e1;
                auto u2 = o2 + e2;

                NdVector<spatialDims> overlap_origin, overlap_upper, overlap_extent;
                for(unsigned d = 0; d < spatialDims; ++d)
                {
                    overlap_origin[d] = std::max(o1[d], o2[d]);
                    overlap_upper[d] = std::min(u1[d], u2[d]);
                    overlap_extent[d] = overlap_upper[d] > overlap_origin[d] ? overlap_upper[d] - overlap_origin[d] : 0;
                }
                return {overlap_origin, overlap_extent};
            }

            HOST_INLINE std::pair<std::deque<size_t>, std::deque<size_t>> classifyPatches(
                WriterThreadState* params,
                ::openPMD::ParticleSpecies particleSpecies)
            {
                std::string const component_names[] = {"x", "y", "z"};

                size_t patches = particleSpecies.particlePatches["numPtcls"].getExtent()[0];

                std::vector<NdVector<spatialDims>> offsets(patches);
                std::vector<NdVector<spatialDims>> extents(patches);

                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    std::shared_ptr<uint64_t> patchOriginHandle
                        = particleSpecies.particlePatches["offset"][component_names[d]].load<uint64_t>();
                    std::shared_ptr<uint64_t> patchExtentHandle
                        = particleSpecies.particlePatches["extent"][component_names[d]].load<uint64_t>();
                    particleSpecies.seriesFlush();
                    for(size_t i = 0; i < patches; ++i)
                    {
                        offsets[i][d] = patchOriginHandle.get()[i];
                        extents[i][d] = patchExtentHandle.get()[i];
                    }
                }

                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                acclib::Selection<spatialDims> const ownedDomain = gridPartition.getLocalRegion();
                acclib::Selection<spatialDims> const whole_domain = gridPartition.getGlobalRegion();
                NdVector<spatialDims> localToGlobalShift(ownedDomain.offset + whole_domain.offset);

                NdVector<spatialDims> const patchOrigin
                    = localToGlobalShift + params->windowOriginInDomain;
                NdVector<spatialDims> const patchSpan = params->window.localDimensions.size;
                math::Vector<bool, spatialDims> true_;
                for(unsigned d = 0; d < spatialDims; ++d)
                {
                    true_[d] = true;
                }

                std::deque<size_t> containedPatches;
                std::deque<size_t> overlappingPatches;
                size_t unmatchedCount = 0;
                for(size_t i = 0; i < patches; ++i)
                {
                    if((patchOrigin <= offsets[i]) == true_
                       && ((offsets[i] + extents[i]) <= (patchOrigin + patchSpan)) == true_)
                    {
                        containedPatches.emplace_back(i);
                    }
                    else if(
                        overlapRegion(offsets[i], extents[i], patchOrigin, patchSpan).second.componentProduct()
                        != 0)
                    {
                        overlappingPatches.emplace_back(i);
                    }
                    else
                    {
                        ++unmatchedCount;
                    }
                }

                log<codeLog::FILE_IO>(
                    "openPMD: Found %1% fully and %2% partially matching particle patch(es). %3% "
                    "patch was / patches were not matched.")
                    % containedPatches.size() % overlappingPatches.size() % unmatchedCount;

                return std::make_pair(std::move(containedPatches), std::move(overlappingPatches));
            }
        };


    }

}

#endif
