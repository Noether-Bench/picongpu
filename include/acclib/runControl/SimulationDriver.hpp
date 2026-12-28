

#pragma once

#include "StopWatch.hpp"
#include "acclib/Environment.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"
#include "acclib/moduleSystem/IModule.hpp"
#include "acclib/moduleSystem/Slice.hpp"
#include "acclib/types.hpp"

#include <string>
#include <vector>

namespace acclib
{
    template<unsigned DIM, typename CheckpointPolicy>
    class SimulationDriver : public IModule
    {
    public:
        using TimeSliceSeq = std::vector<moduleSystem::Slice>;

        SimulationDriver();

        ~SimulationDriver() override;

        virtual void advanceOneStep(uint32_t currentStep) = 0;

        virtual void init() = 0;

        virtual uint32_t restoreOrInitStep() = 0;

        virtual void resetEverything(uint32_t currentStep) = 0;

        virtual void windowSlideCheck(uint32_t currentStep) = 0;

        virtual void triggerModules(uint32_t currentStep);

        virtual void writeStepOutputs(uint32_t currentStep);

        DomainDecomposer<DIM>& accessGridController()
        {
            return Environment<DIM>::get().DomainDecomposer();
        }

        void printStepTiming(StopWatch& computeTimer, StopWatch&, double& averageStepTime, uint32_t currentStep);

        virtual void launchRun();

        void pluginDeclareOptions(po::options_description& desc) override;

        std::string pluginDisplayName() const override
        {
            return "SimulationDriver";
        }

        void pluginSetup() override;

        void pluginRelease() override
        {
        }

        void restart(uint32_t, std::string const) override
        {
        }

        void checkpoint(uint32_t, std::string const) override
        {
        }

    protected:
        uint32_t stepCount{0};

        CheckpointPolicy checkpointer;
        std::string author;

        bool useDeviceDirect{false};


    private:
        void processStepSignals(uint32_t const currentStep);

        void computeProgressSteps();

        bool output = false;

        uint16_t progress;
        uint32_t reportEverySteps;

        bool stepReportEnabled = false;
        TimeSliceSeq stepReportSeq;
        std::string reportScheduleText;
        uint32_t lastReportedStep = 0u;

        StopWatch tRun;
        StopWatch tStartup;
    };

}
