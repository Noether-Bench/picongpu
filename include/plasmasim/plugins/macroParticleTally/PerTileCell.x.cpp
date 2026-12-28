
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/particles/filter/filter.hpp"
#    include "plasmasim/plugins/IStatelessPlugin.hpp"
#    include "plasmasim/plugins/PluginCatalog.hpp"
#    include "plasmasim/plugins/common/particleMeshDataAttributes.hpp"
#    include "plasmasim/plugins/common/particleMeshDataFileSuffix.hpp"
#    include "plasmasim/plugins/common/particleMeshDataMetaWriter.hpp"

#    include <acclib/dataHandling/DatasetRegistry.hpp>
#    include <acclib/workerTeam/IndexSweep.hpp>
#    include <acclib/mappings/kernel/AreaTiling.hpp>
#    include <acclib/mappings/simulation/Filesystem.hpp>
#    include <acclib/memory/buffers/GridStore.hpp>
#    include <acclib/memory/shared/Allocate.hpp>
#    include <acclib/mpi/MPISubgroupReducer.hpp>
#    include <acclib/mpi/reductionStrategies/Reduce.hpp>
#    include <acclib/particles/algorithm/IndexSweep.hpp>

#    include <fstream>
#    include <iomanip>
#    include <iostream>
#    include <memory>
#    include <string>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    using namespace acclib;

    struct CountMacroParticle
    {
        template<typename PtclBox, typename TallyBox, typename Mapping, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, PtclBox ptclBox, TallyBox tallyBox, Mapping tiler) const
        {
            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            NdVector<spatialDims> const tileCellIdxNoGuard = linearTileIdx - tiler.getGuardingTileCells();

            ACCLIB_SMEM(worker, tallyValue, unsigned64_cu);

            auto leaderOnly = workerTeam::makeLeader(worker);

            leaderOnly([&]() { tallyValue = 0; });
            worker.sync();

            auto particleLoop = acclib::particles::algorithm::acc::makeIndexSweep(worker, ptclBox, linearTileIdx);

            particleLoop(
                [&tallyValue](auto const& laneExecutor, auto&  )
                {
                    alpaka::atomicAdd(
                        laneExecutor.getAccelerator(),
                        &tallyValue,
                        static_cast<unsigned64_cu>(1LU),
                        ::alpaka::hierarchy::Threads{});
                });

            worker.sync();

            leaderOnly(
                [&]()
                {
                    ACCLIB_DEVICE_ASSERT_MSG(
                        tallyValue == particleLoop.numPtcls(),
                        "[makroParticlesCounter] Number of particles counted and given by the iteration algorithm "
                        "differ.");
                    tallyBox(tileCellIdxNoGuard) = tallyValue;
                });
        }
    };

    template<class SpeciesStorageType>
    class PerTileCell : public IStatelessPlugin
    {
    private:
        typedef TilingDesc::TileCellSize TileCellSize;
        typedef GridStore<size_t, spatialDims> TileCountBuffer;

        std::string triggerInterval;
        std::string m_filenameExtension = openPMD::selectFileSuffix();
        std::string m_iterationInfix = "_%06T";

        std::string pluginName;
        std::string outputPrefix;
        std::string outputFolderName;
        TilingDesc* cellSetup;

        mpi::MPISubgroupReducer reduce;

        std::unique_ptr<TileCountBuffer> localTallies;

        std::unique_ptr<::openPMD::Series> m_outputSeries;

        ::openPMD::Offset m_chunkOffset;
        ::openPMD::Extent m_extent;

    public:
        PerTileCell()
            : pluginName("PerTileCell: create hdf5 with macro particle count per tileCell")
            , outputPrefix(SpeciesStorageType::PageType::getName() + std::string("_macroParticlesPerSuperCell"))
            , outputFolderName(outputPrefix)
            , cellSetup(nullptr)
        {
            Environment<>::get().ModuleConnector().registerModule(this);
        }

        virtual ~PerTileCell()
        {
        }

        void notify(uint32_t currentStep) override
        {
            countMacroParticles<INNER + OUTER>(currentStep);
        }

        void pluginDeclareOptions(po::options_description& desc) override
        {
            desc.add_options()(
                (outputPrefix + ".period").c_str(),
                po::value<std::string>(&triggerInterval),
                "enable plugin [for each n-th step]");
            desc.add_options()(
                (outputPrefix + ".ext").c_str(),
                po::value<std::string>(&m_filenameExtension),
                ("openPMD filename extension (default: '" + m_filenameExtension + "')").c_str());
            desc.add_options()(
                (outputPrefix + ".infix").c_str(),
                po::value<std::string>(&m_iterationInfix),
                "openPMD filename infix (default: '_%06T' for file-based iteration layout, pluck 'NULL' for "
                "group-based layout");
        }

        std::string pluginDisplayName() const override
        {
            return pluginName;
        }

        void setTilingDescription(TilingDesc* cellSetup) override
        {
            this->cellSetup = cellSetup;
        }

    private:
        void pluginSetup() override
        {
            if(!triggerInterval.empty())
            {
                Environment<>::get().ModuleConnector().setTriggerPeriod(this, triggerInterval);
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
                NdVector<spatialDims> localTileCells(gridPartition.getLocalRegion().size / TileCellSize::toRuntimeVector());
                localTallies = std::make_unique<TileCountBuffer>(localTileCells);

                DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                if(gc.getRankInWorld() == 0)
                {
                    acclib::Filesystem::get().makeSharedDirectory(outputFolderName);
                }
            }
        }

        void pluginRelease() override
        {
            m_outputSeries.reset();
        }

        template<uint32_t REGION>
        void countMacroParticles(uint32_t currentStep)
        {
            openOutputSeries();

            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            auto particles = dc.get<SpeciesStorageType>(SpeciesStorageType::PageType::getName());

            using TileCellSize = TilingDesc::TileCellSize;
            auto const tiler = makeAreaTiler<REGION>(*cellSetup);

            ACCLIB_LOCKSTEP_KERNEL(CountMacroParticle{})
                .config(tiler.launchGridExtent(), *particles)(
                    particles->getDevicePtclBox(),
                    localTallies->getDeviceStore().getAccessor(),
                    tiler);

            localTallies->downloadToHost();


            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();

            auto const tileCellSize = TileCellSize::toRuntimeVector();
            NdVector<spatialDims> localPatchSize(gridPartition.getLocalRegion().size / tileCellSize);
            NdVector<spatialDims> subDomainOrigin(gridPartition.getLocalRegion().offset / tileCellSize);
            NdVector<spatialDims> wholeDomainCells(gridPartition.getGlobalRegion().size / tileCellSize);

            ::openPMD::Extent globalTileExtent(spatialDims);

            ::openPMD::Extent domainOriginOffset(spatialDims);
            ::openPMD::Offset localTileExtent(spatialDims);

            for(::openPMD::Extent::value_type d = 0; d < spatialDims; ++d)
            {
                globalTileExtent[spatialDims - d - 1] = wholeDomainCells[d];
                domainOriginOffset[spatialDims - d - 1] = subDomainOrigin[d];
                localTileExtent[spatialDims - d - 1] = localPatchSize[d];
            }

            size_t* ptr = localTallies->getHostStore().data();

            eventHub::currentTransactionEvent().awaitTaskDone();

            auto iteration = m_outputSeries->writeIterations()[currentStep];

            auto mesh = iteration.meshes["makroParticlePerSupercell"];

            openPMD::MeshAttributeSetter meshAttributeSetter(currentStep);
            for(uint32_t d = 0; d < spatialDims; ++d)
                meshAttributeSetter.m_cellSpacing[spatialDims - d - 1] *= tileCellSize[d];

            mesh.resetDataset({::openPMD::determineDatatype<size_t>(), globalTileExtent});
            meshAttributeSetter(mesh);
            mesh.storeChunk(
                std::shared_ptr<size_t>{ptr, [](auto const*) {}},
                domainOriginOffset,
                localTileExtent);

            openPMD::MetaAttributeWriter metaAttributeWriter;
            metaAttributeWriter(
                *m_outputSeries,
                iteration,
                currentStep,
                  false,
                  false,
                  false);

            iteration.close();
        }

        void openOutputSeries()
        {
            if(!m_outputSeries)
            {
                DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();

                std::string infix = m_iterationInfix;
                if(infix == "NULL")
                {
                    infix = "";
                }
                std::string filename = outputFolderName + std::string("/makroParticlePerSupercell") + infix
                                       + std::string(".") + m_filenameExtension;
                log<codeLog::FILE_IO>("openPMD open Series at: %1%") % filename;

                m_outputSeries = std::make_unique<::openPMD::Series>(
                    filename,
                    ::openPMD::Access::CREATE,
                    gc.getCommLink().getCartComm());
            }
        }
    };

}

CODE_REGISTER_SPECIES_PLUGIN(plasmasim::PerTileCell<boost::mpl::_1>);

#endif
