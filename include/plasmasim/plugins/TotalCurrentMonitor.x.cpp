
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/plugins/IStatelessPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/workerTeam.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/memory/shared/Allocate.hpp>

#include <iostream>
#include <memory>

namespace plasmasim
{
    using namespace acclib;

    namespace po = boost::program_options;

    using CurrentFieldDataBox = CurrentField::FieldViewType;

    struct CurrentSumKernel
    {
        template<typename Mapping, typename T_Executor>
        DEVICE_INLINE void operator()(T_Executor const& worker, CurrentFieldDataBox currentDensityField, vec3_X* currentAccum, Mapping tiler) const
        {
            using TileCellSize = typename Mapping::TileCellSize;

            ACCLIB_SMEM(worker, shm_currentSum, vec3_X);

            auto onlyLeader = workerTeam::makeLeader(worker);

            onlyLeader([&]() { shm_currentSum = vec3_X::create(0.0); });

            worker.sync();

            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));

            constexpr uint32_t cellsPerTile = acclib::math::CT::extentProd<TileCellSize>::type::value;
            workerTeam::makeIndexSweep<cellsPerTile>(worker)(
                [&](int32_t const linearIdx)
                {
                    auto const cellIdxWithinTileCell = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);
                    NdVector<spatialDims> const cell(linearTileIdx * TileCellSize::toRuntimeVector() + cellIdxWithinTileCell);
                    vec3_X const myJ = currentDensityField(cell);
                    alpaka::atomicAdd(worker.getAccelerator(), &(shm_currentSum.x()), myJ.x(), ::alpaka::hierarchy::Threads{});
                    alpaka::atomicAdd(worker.getAccelerator(), &(shm_currentSum.y()), myJ.y(), ::alpaka::hierarchy::Threads{});
                    alpaka::atomicAdd(worker.getAccelerator(), &(shm_currentSum.z()), myJ.z(), ::alpaka::hierarchy::Threads{});
                });

            worker.sync();

            onlyLeader(
                [&]()
                {
                    alpaka::atomicAdd(worker.getAccelerator(), &(currentAccum->x()), shm_currentSum.x(), ::alpaka::hierarchy::Blocks{});
                    alpaka::atomicAdd(worker.getAccelerator(), &(currentAccum->y()), shm_currentSum.y(), ::alpaka::hierarchy::Blocks{});
                    alpaka::atomicAdd(worker.getAccelerator(), &(currentAccum->z()), shm_currentSum.z(), ::alpaka::hierarchy::Blocks{});
                });
        }
    };

    class TotalCurrentMonitor : public IStatelessPlugin
    {
    private:
        TilingDesc* cellSetup{nullptr};
        std::string triggerInterval;

        std::unique_ptr<GridStore<vec3_X, AXES1>> totalCurrentBuffer;

    public:
        TotalCurrentMonitor()
        {
            Environment<>::get().ModuleConnector().registerModule(this);
        }

        ~TotalCurrentMonitor() override = default;

        void notify(uint32_t currentStep) override
        {
            int const rank = Environment<spatialDims>::get().DomainDecomposer().getRankInWorld();
            vec3_X const currentAccum = fetchTotalCurrent();


            auto const physicalCurrent = vec3_X(
                currentAccum.x() * sim.scaledUnits.getCellExtent().y() * sim.scaledUnits.getCellExtent().z(),
                currentAccum.y() * sim.scaledUnits.getCellExtent().x() * sim.scaledUnits.getCellExtent().z(),
                currentAccum.z() * sim.scaledUnits.getCellExtent().x() * sim.scaledUnits.getCellExtent().y());

            vec3_64 physicalCurrent_SI(
                scalar_64(physicalCurrent.x()) * (sim.unit.charge() / sim.unit.time()),
                scalar_64(physicalCurrent.y()) * (sim.unit.charge() / sim.unit.time()),
                scalar_64(physicalCurrent.z()) * (sim.unit.charge() / sim.unit.time()));

            using dbl = std::numeric_limits<scalar_64>;

            std::cout.precision(dbl::digits10);
            if(math::abs(currentAccum.x()) + math::abs(currentAccum.y()) + math::abs(currentAccum.z()) != scalar_X(0.0))
                std::cout << "[ANALYSIS] [" << rank << "] [COUNTER] [TotalCurrentMonitor] [" << currentStep << std::scientific
                          << "] " << physicalCurrent_SI << " euclideanNorm:" << acclib::math::euclideanNorm(physicalCurrent_SI) << std::endl;
        }

        void pluginDeclareOptions(po::options_description& desc) override
        {
            desc.add_options()(
                "sumcurr.period",
                po::value<std::string>(&triggerInterval),
                "enable plugin [for each n-th step]");
        }

        std::string pluginDisplayName() const override
        {
            return "TotalCurrentMonitor";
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
                totalCurrentBuffer = std::make_unique<GridStore<vec3_X, AXES1>>(
                    NdVector<AXES1>(1));

                Environment<>::get().ModuleConnector().setTriggerPeriod(this, triggerInterval);
            }
        }

        vec3_X fetchTotalCurrent()
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
            auto currentDensityField = dc.get<CurrentField>(CurrentField::getName());

            totalCurrentBuffer->getDeviceStore().setValue(vec3_X::create(0.0));

            auto const tiler = makeAreaTiler<INNER + OUTER>(*cellSetup);

            ACCLIB_LOCKSTEP_KERNEL(CurrentSumKernel{})
                .config(
                    tiler.launchGridExtent(),
                    TileCellSize{})(currentDensityField->getDeviceView(), totalCurrentBuffer->getDeviceStore().data(), tiler);

            totalCurrentBuffer->downloadToHost();
            return totalCurrentBuffer->getHostStore().getAccessor()[0];
        }
    };
}

CODE_REGISTER_PLUGIN(plasmasim::TotalCurrentMonitor);
