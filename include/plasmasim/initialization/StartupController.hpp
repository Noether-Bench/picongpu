
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/MagneticField.hpp"
#include "plasmasim/fields/ElectricField.hpp"
#include "plasmasim/fields/EmFieldSolver/StepLimitChecker.hpp"
#include "plasmasim/fields/EmFieldSolver/waveRelation/WaveRelationSolver.hpp"
#include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#include "plasmasim/fields/EmFieldSolver/subcycling/IsSubcycled.hpp"
#include "plasmasim/fields/injectedFieldModule/ActiveProfiles.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/profiles.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPeakEField.hpp"
#include "plasmasim/fields/injectedFieldModule/traits/GetPhaseSpeed.hpp"
#include "plasmasim/particles/traits/DensityScaleTrait.hpp"
#include "plasmasim/plugins/IStatelessPlugin.hpp"

#include <acclib/Environment.hpp>
#include <acclib/algorithms/math/Constants.hpp>
#include <acclib/assert.hpp>
#include <acclib/moduleSystem/ModuleConnector.hpp>

namespace plasmasim
{
    using namespace acclib;


    namespace po = boost::program_options;

    class StartupController : public IStatelessPlugin
    {
    public:
        StartupController() = default;

        ~StartupController() override = default;

        void restart(uint32_t restartIteration, std::string const resumeFolder) override
        {
            log<codeLog::RUN_STATE>("Restarting simulation from timestep %1% in directory '%2%'") % restartIteration
                % resumeFolder;

            Environment<>::get().ModuleConnector().restartModules(restartIteration, resumeFolder);

            DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
            eventHub::syncAllRanks(gc.getCommLink().getCartComm());
            eventHub::currentTransactionEvent().awaitTaskDone();
            alpaka::wait(manager::Device<AcceleratorDevice>::get().current());

            log<codeLog::RUN_STATE>("Loading from persistent data finished");
        }

        template<typename T_ParticleGroup = boost::mpl::_1>
        struct LogPlasmaFrequency
        {
            void operator()()
            {
                using PageType = typename T_ParticleGroup::PageType;
                scalar_32 const charge = traits::frame::weightedCharge<PageType>();
                scalar_32 const mass = traits::frame::particleMassOf<PageType>();
                auto const relativeDensity = traits::DensityScaleTrait<T_ParticleGroup>::type::sampleField();
                auto const speciesDensity = REFERENCE_DENSITY * relativeDensity;
                auto const plasmaFreq_dt = sqrt(speciesDensity * charge / mass * charge / sim.scaledUnits.getPermittivity()) * sim.scaledUnits.getStepSize();
                log<codeLog::MODEL_EVENTS>("species %2%: omega_p * dt <= 0.1 ? (omega_p * dt = %1%)") % plasmaFreq_dt
                    % PageType::getName();
            }
        };

        void reportSetup()
        {
            if(Environment<spatialDims>::get().DomainDecomposer().getRankInWorld() == 0)
            {
                auto cflLimit = fields::emSchemes::StepLimitChecker<fields::FieldUpdater>{}();
                auto const usesSubstepping = fields::emSchemes::traits::IsSubCycle<fields::FieldUpdater>::value;
                auto const timeStepLabel = std::string{(!(usesSubstepping) ? ("dt") : ("substepping_dt"))};
                auto const courantCheckMessage
                    = std::string{"Field solver condition: c * "} + timeStepLabel + " <= %1% ? (c * " + timeStepLabel + " = %2%)";
                log<codeLog::MODEL_EVENTS>(courantCheckMessage.c_str()) % cflLimit % (sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getStepSize());

                reportDispersion();

                using SpeciesHavingMass =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, relativeMass<>>::type;
                using SpeciesHavingMassCharge =
                    typename acclib::particles::traits::SpeciesByFlag<SpeciesHavingMass, relativeCharge<>>::type;
                meta::IndexSweep<SpeciesHavingMassCharge, LogPlasmaFrequency<>> logPlasmaFrequency;
                log<codeLog::MODEL_EVENTS>("Resolving plasma oscillations?\n"
                                     "   Estimates are based on DensityRatio to REFERENCE_DENSITY of each species\n"
                                     "   (see: density_param.hpp, speciesDefinition_param.hpp).\n"
                                     "   It does not cover other forms of initialization");
                logPlasmaFrequency();

                int const localCellTotal = cellSetup->getCellLayout().coreExtentND().componentProduct();
                log<codeLog::MODEL_EVENTS>("macro particles per device: %1%")
                    % (localCellTotal * NOMINAL_PARTICLES_PER_VOXEL * (acclib::mp_size<AllSpeciesList>::value));
                log<codeLog::MODEL_EVENTS>("nominal macro particle weighting: %1%")
                    % (sim.unit.nominalNumParticlesPerMacroParticle());

                auto const logUnit = [](char const* format, auto const value)
                { log<codeLog::MODEL_EVENTS>(format) % value; };
                logUnit("sim.unit.speed() %1%", sim.unit.speed());
                logUnit("sim.unit.time() %1%", sim.unit.time());
                logUnit("sim.unit.length() %1%", sim.unit.length());
                logUnit("sim.unit.mass() %1%", sim.unit.mass());
                logUnit("sim.unit.charge() %1%", sim.unit.charge());
                logUnit("sim.unit.eFieldScale() %1%", sim.unit.eFieldScale());
                logUnit("sim.unit.bFieldScale() %1%", sim.unit.bFieldScale());
                logUnit("sim.unit.energyScale() %1%", sim.unit.energyScale());
            }
        }

        void notify(uint32_t) override
        {
        }

        void pluginDeclareOptions(po::options_description& desc) override
        {
        }

        std::string pluginDisplayName() const override
        {
            return "Initializers";
        }

        void setTilingDescription(TilingDesc* cellSetup) override
        {
            ACCLIB_ASSERT(cellSetup != nullptr);
            this->cellSetup = cellSetup;
        }

    private:
        TilingDesc* cellSetup{nullptr};

        std::string restartSnapshotPath;

        template<typename T_UserProfile>
        struct PrintInjectedFieldDispersion
        {
            void operator()() const
            {
                auto const showDispersion = (fields::injectedFieldModule::traits::fieldAmplitude<T_UserProfile> > 0.0_X);
                if(showDispersion)
                {
                    auto const phaseSpeed = fields::injectedFieldModule::traits::getPhaseSpeed<T_UserProfile>();
                    auto const phaseSpeedRelLight = phaseSpeed / sim.scaledUnits.getLightVelocity();
                    auto const message = std::string{"Incident field \""} + T_UserProfile::getName()
                                         + "\" numerical freqRelation: v_phase = %1% * c";
                    log<codeLog::MODEL_EVENTS>(message.c_str()) % phaseSpeedRelLight;
                }
            }
        };

        void reportDispersion()
        {
            using namespace fields;
            using InjectedFieldProfiles = fields::injectedFieldModule::UniqueActiveProfiles;
            meta::IndexSweep<InjectedFieldProfiles, PrintInjectedFieldDispersion<boost::mpl::_1>>
                printInjectedFieldDispersion;
            printInjectedFieldDispersion();
        }
    };

}
