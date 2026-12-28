
#pragma once

#include "common/textCheckpointIO.hpp"
#include "plasmasim/fields/CurrentField.hpp"
#include "plasmasim/fields/FieldScratchOperations.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/workerTeam/IndexSweep.hpp>
#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/math/vector/Int.hpp>
#include <acclib/math/vector/UnsignedAliases.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>
#include <acclib/static_assert.hpp>

#include <sstream>
#include <stdexcept>

namespace plasmasim
{
    GaussLawCheck::GaussLawCheck()
        : name(
              "GaussLawCheck: Print the maximum charge deviation between particles and div E to textfile "
              "'chargeConservation.dat'")
        , prefix("chargeConservation")
        , filename("chargeConservation.dat")
        , cellSetup(nullptr)
    {
        Environment<>::get().ModuleConnector().registerModule(this);
    }

    void GaussLawCheck::pluginDeclareOptions(po::options_description& desc)
    {
        desc.add_options()(
            (this->prefix + ".period").c_str(),
            po::value<std::string>(&this->triggerInterval),
            "enable plugin [for each n-th step]");
    }

    std::string GaussLawCheck::pluginDisplayName() const
    {
        return this->name;
    }

    void GaussLawCheck::pluginSetup()
    {
        if(this->triggerInterval.empty())
            return;

        Environment<>::get().ModuleConnector().setTriggerPeriod(this, this->triggerInterval);

        constexpr uint32_t reductionBufferSize = 1024u;
        maxReducer = std::make_unique<algorithms::CollectiveReduction>(reductionBufferSize);
        maxReducer->participate(true);

        if(maxReducer->isResultReady(mpiReductionKind))
        {
            this->output_file.open(this->filename.c_str(), std::ios_base::app);
            if(!this->output_file.is_open())
            {
                throw std::runtime_error("GaussLawCheck: could not open output file " + this->filename);
            }
            this->output_file << "#timestep max-charge-deviation unit[As]" << std::endl;
        }
    }

    void GaussLawCheck::restart(uint32_t restartIteration, std::string const resumeFolder)
    {
        if(this->triggerInterval.empty())
            return;

        if(!maxReducer->isResultReady(mpiReductionKind))
            return;

        loadTextCheckpoint(this->filename, restartIteration, resumeFolder, this->output_file);
    }

    void GaussLawCheck::checkpoint(uint32_t currentStep, std::string const checkpointFolder)
    {
        if(this->triggerInterval.empty())
            return;

        if(!maxReducer->isResultReady(mpiReductionKind))
            return;

        saveTextCheckpoint(this->filename, currentStep, checkpointFolder, this->output_file);
    }

    void GaussLawCheck::setTilingDescription(TilingDesc* cellSetup)
    {
        this->cellSetup = cellSetup;
    }

    namespace detail
    {
        struct BackwardDivergence
        {
        protected:
            template<typename ValueType, typename Field, typename T_Step, typename T_CellExtent>
            HOST_DEVICE_INLINE static ValueType backwardDifference(
                Field field,
                T_Step const& backwardStep,
                uint32_t const component,
                T_CellExtent const cellExtent)
            {
                ValueType const inverseCellExtent = scalar_X(1.0) / cellExtent;
                return ((*field)[component] - field(backwardStep)[component]) * inverseCellExtent;
            }
        };

        template<uint32_t dim, typename ValueType>
        struct Div;

        template<typename ValueType>
        struct Div<AXES3, ValueType> : BackwardDivergence
        {
            using result_type = ValueType;

            template<typename Field>
            HOST_DEVICE_INLINE ValueType operator()(Field field) const
            {
                return backwardDifference<ValueType>(field, NdVector<AXES3>(-1, 0, 0), 0u, sim.scaledUnits.getCellExtent().x())
                       + backwardDifference<ValueType>(field, NdVector<AXES3>(0, -1, 0), 1u, sim.scaledUnits.getCellExtent().y())
                       + backwardDifference<ValueType>(field, NdVector<AXES3>(0, 0, -1), 2u, sim.scaledUnits.getCellExtent().z());
            }
        };

        template<typename ValueType>
        struct Div<AXES2, ValueType> : BackwardDivergence
        {
            using result_type = ValueType;

            template<typename Field>
            HOST_DEVICE_INLINE ValueType operator()(Field field) const
            {
                return backwardDifference<ValueType>(field, NdVector<AXES2>(-1, 0), 0u, sim.scaledUnits.getCellExtent().x())
                       + backwardDifference<ValueType>(field, NdVector<AXES2>(0, -1), 1u, sim.scaledUnits.getCellExtent().y());
            }
        };

        template<typename T_SpeciesArg, typename T_Region>
        struct ChargeDensityEvaluator
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            static uint32_t const area = T_Region::value;

            HOST_INLINE void operator()(FieldScratch& fieldScratch, uint32_t const currentStep) const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

                auto speciesScratch = dc.get<ResolvedSpecies>(ResolvedSpecies::PageType::getName());

                using ChargeDensityOperator = typename particles::particleFieldDerivation::CreateFieldScratchOperation_t<
                    ResolvedSpecies,
                    particles::particleFieldDerivation::projectedAttributes::ChargePerVolume>::FieldUpdater;

                computeFieldScratchValue<area, ChargeDensityOperator>(fieldScratch, *speciesScratch, currentStep);
            }
        };
    }

    template<typename T>
    using SpeciesSuitableForGaussLaw =
        typename particles::traits::SpeciesSuitableForSolver<T, GaussLawCheck>::type;

    void GaussLawCheck::notify(uint32_t currentStep)
    {
        typedef TileCellSize BlockExtent;

        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

        ACCLIB_CASSERT_MSG(_please_allocate_at_least_one_FieldTmp_in_memory_param, fieldScratchNumSlots > 0);
        auto fieldScratch = dc.get<FieldScratch>(FieldScratch::getSimDataId(0));
        fieldScratch->getGridStorage().getDeviceStore().setValue(FieldScratch::ValueType(0.0));

        using SuitableSpecies = acclib::mp_filter<SpeciesSuitableForGaussLaw, AllSpeciesList>;


        meta::IndexSweep<
            SuitableSpecies,
            plasmasim::detail::ChargeDensityEvaluator<boost::mpl::_1, acclib::mp_int<INNER + OUTER>>,
            boost::mpl::_1>
            evaluateChargeDensity;
        evaluateChargeDensity(*fieldScratch, currentStep);

        JobTicket fieldScratchEvent = fieldScratch->asyncExchange(eventHub::currentTransactionEvent());
        eventHub::assignTransactionEvent(fieldScratchEvent);

        auto electricField = dc.get<ElectricField>(ElectricField::getName());

        auto const deviationKernel = [] ALPAKA_FN_ACC(auto const& worker, auto tiler, auto chargeDensityBox, auto electricFieldBox)
        {
            NdVector<spatialDims> const linearTileIdx(tiler.getTileCellIndex(worker.blockDomainIndexND()));
            NdVector<spatialDims> const tilecellOriginIdx = linearTileIdx * TileCellSize::toRuntimeVector();
            constexpr uint32_t cellsPerTileCell = acclib::math::CT::extentProd<TileCellSize>::type::value;

            workerTeam::makeIndexSweep<cellsPerTileCell>(worker)(
                [&](int32_t const linearIdx)
                {
                    NdVector<spatialDims> const inTileCellIndex
                        = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), linearIdx);

                    auto worldCellIndex = tilecellOriginIdx + inTileCellIndex;

                    auto div = plasmasim::detail::Div<spatialDims, typename FieldScratch::ValueType>{};

                    chargeDensityBox(worldCellIndex).x() = acclib::math::euclideanNorm(
                        div(electricFieldBox.shift(worldCellIndex)) * sim.scaledUnits.getPermittivity() - chargeDensityBox(worldCellIndex).x());
                });
        };

        auto const tiler = makeAreaTiler<INNER + OUTER>(*this->cellSetup);

        ACCLIB_LOCKSTEP_KERNEL(deviationKernel)
            .config(tiler.launchGridExtent(), TileCellSize{})(
                tiler,
                fieldScratch->getGridStorage().getDeviceStore().getAccessor(),
                electricField->getGridStorage().getDeviceStore().getAccessor());

        auto chargeGridLayout = fieldScratch->getCellLayout();
        int chargeCellCount = chargeGridLayout.coreExtentND().componentProduct();

        using FlatBoxView = DataAccessorDim1<typename FieldScratch::FieldViewType>;
        FlatBoxView dim1Reader(
            fieldScratch->getGridStorage().getDeviceStore().getAccessor().shift(chargeGridLayout.guardExtentND()),
            chargeGridLayout.coreExtentND());

        auto maxDeviation = (*maxReducer)(acclib::math::operation::Max(), dim1Reader, chargeCellCount, mpiReductionKind);

        if(maxReducer->isResultReady(mpiReductionKind))
        {
            this->output_file << currentStep << " "
                              << (maxDeviation * sim.scaledUnits.getCellExtent().componentProduct()).x() << " "
                              << sim.unit.charge() << std::endl;
        }
    }

}
