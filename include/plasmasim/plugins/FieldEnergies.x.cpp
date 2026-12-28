
#include "common/textCheckpointIO.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/plugins/IMappedPlugin.hpp"
#include "plasmasim/plugins/PluginCatalog.hpp"

#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/device/Reduce.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/DataAccessorDim1.hpp>
#include <acclib/memory/boxes/DataAccessorUnaryMap.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>

#include <fstream>
#include <iostream>
#include <memory>

namespace plasmasim
{
    using namespace acclib;

    namespace po = boost::program_options;

    namespace fieldEnergyOps
    {
        template<typename T_Item>
        struct toFloat64
        {
            using result = typename TypeConvert<scalar_64, T_Item>::result;

            HOST_DEVICE_INLINE result operator()(T_Item const& value) const
            {
                return precisionConvert<scalar_64>(value);
            }
        };

        template<typename T_Item>
        struct squareEachComponent
        {
            using result = T_Item;

            HOST_DEVICE_INLINE result operator()(T_Item const& value) const
            {
                return value * value;
            }
        };

    }

    class FieldEnergies : public IMappedPlugin
    {
    private:
        TilingDesc* cellSetup{nullptr};
        std::string triggerInterval;

        std::string pluginName;
        std::string outputPrefix;
        std::string filename;
        std::ofstream dumpFile;
        bool emitOnThisRank{false};

        mpi::MPISubgroupReducer reduceHandle;

        std::unique_ptr<acclib::device::Reduce> deviceReducer;

        using EnergyValueType = promotedType<scalar_64, MagneticField::ValueType>::type;

    public:
        FieldEnergies()
            : pluginName("FieldEnergies: calculate the energyScale of the fields")
            , outputPrefix(std::string("fields_energy"))
            , filename(outputPrefix + ".dat")

        {
            Environment<>::get().ModuleConnector().registerModule(this);
        }

        ~FieldEnergies() override = default;

        void notify(uint32_t currentStep) override
        {
            computeFieldEnergies(currentStep);
        }

        void pluginDeclareOptions(po::options_description& desc) override
        {
            desc.add_options()(
                (outputPrefix + ".period").c_str(),
                po::value<std::string>(&triggerInterval),
                "enable plugin [for each n-th step]");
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
            if(triggerInterval.empty())
                return;

            deviceReducer = std::make_unique<acclib::device::Reduce>(1024);
            emitOnThisRank = reduceHandle.isResultReady(mpi::reductionStrategies::Reduce());

            if(emitOnThisRank)
            {
                dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::trunc);
                if(!dumpFile)
                {
                    std::cerr << "Can't open file [" << filename << "] for output, disable plugin output. "
                              << std::endl;
                    emitOnThisRank = false;
                }
                dumpFile << "#step total[Joule] Bx[Joule] By[Joule] Bz[Joule] Ex[Joule] Ey[Joule] Ez[Joule]"
                        << " \n";
            }
            Environment<>::get().ModuleConnector().setTriggerPeriod(this, triggerInterval);
        }

        void pluginRelease() override
        {
            if(!triggerInterval.empty())
            {
                if(emitOnThisRank)
                {
                    dumpFile.flush();
                    dumpFile << std::endl;
                    if(dumpFile.fail())
                        std::cerr << "Error on flushing file [" << filename << "]. " << std::endl;
                    dumpFile.close();
                }
            }
        }

        void restart(uint32_t restartIteration, std::string const resumeFolder) override
        {
            if(!emitOnThisRank)
                return;

            emitOnThisRank = loadTextCheckpoint(filename, restartIteration, resumeFolder, dumpFile);
        }

        void checkpoint(uint32_t currentStep, std::string const checkpointFolder) override
        {
            if(!emitOnThisRank)
                return;

            saveTextCheckpoint(filename, currentStep, checkpointFolder, dumpFile);
        }

        void computeFieldEnergies(uint32_t currentStep)
        {
            DatasetRegistry& dc = Environment<>::get().DatasetRegistry();

            auto electricField = dc.get<ElectricField>(ElectricField::getName());
            auto magneticField = dc.get<MagneticField>(MagneticField::getName());

            EnergyValueType globalEnergyByField[2];
            globalEnergyByField[0] = EnergyValueType::create(0.0);
            globalEnergyByField[1] = EnergyValueType::create(0.0);

            EnergyValueType localEnergyByField[2];
            localEnergyByField[0] = reduceFieldEnergy(magneticField);
            localEnergyByField[1] = reduceFieldEnergy(electricField);

            reduceHandle(
                acclib::math::operation::Add(),
                globalEnergyByField,
                localEnergyByField,
                2,
                mpi::reductionStrategies::Reduce());

            scalar_64 magneticEnergy = 0.0;
            scalar_64 electricEnergy = 0.0;

            for(int d = 0; d < MagneticField::fieldComponentCount; ++d)
            {
                globalEnergyByField[0][d]
                    *= scalar_64(0.5 / sim.scaledUnits.getPermeability() * sim.scaledUnits.getCellExtent().componentProduct());
                globalEnergyByField[1][d]
                    *= scalar_64(sim.scaledUnits.getPermittivity() * sim.scaledUnits.getCellExtent().componentProduct() * 0.5);

                magneticEnergy += globalEnergyByField[0][d];
                electricEnergy += globalEnergyByField[1][d];
            }

            scalar_64 totalEnergy = electricEnergy + magneticEnergy;


            if(emitOnThisRank)
            {
                using dbl = std::numeric_limits<scalar_64>;

                dumpFile.precision(dbl::digits10);
                dumpFile << currentStep << " " << std::scientific << totalEnergy * sim.unit.energyScale() << " "
                        << (globalEnergyByField[0] * sim.unit.energyScale()).toString(" ", "") << " "
                        << (globalEnergyByField[1] * sim.unit.energyScale()).toString(" ", "") << std::endl;
            }
        }

    private:
        template<typename T_GridQuantity>
        EnergyValueType reduceFieldEnergy(std::shared_ptr<T_GridQuantity> field)
        {
            using SquaredFieldBox
                = DataAccessorUnaryMap<typename T_GridQuantity::FieldViewType, fieldEnergyOps::squareEachComponent>;
            using Float64Box = DataAccessorUnaryMap<SquaredFieldBox, fieldEnergyOps::toFloat64>;
            using FlatBoxView = DataAccessorDim1<Float64Box>;

            NdVector<spatialDims> interiorSize = field->getCellLayout().coreExtentND();
            NdVector<spatialDims> ghostWidth = field->getCellLayout().guardExtentND();

            SquaredFieldBox squaredView(field->getDeviceView().shift(ghostWidth));
            Float64Box widenedField(squaredView);
            FlatBoxView lineView(widenedField, interiorSize);

            EnergyValueType localFieldEnergy
                = (*deviceReducer)(acclib::math::operation::Add(), lineView, interiorSize.componentProduct());

            return localFieldEnergy;
        }
    };

}

CODE_REGISTER_PLUGIN(plasmasim::FieldEnergies);
