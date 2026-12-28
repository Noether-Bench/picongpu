
#include "acclib/runControl/SimulationDriver.hpp"

#include "StopWatch.hpp"
#include "acclib/Environment.hpp"
#include "acclib/dataHandling/DatasetRegistry.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/Manager.hpp"
#include "acclib/particles/IdAllocator.hpp"
#include "acclib/moduleSystem/IModule.hpp"
#include "acclib/moduleSystem/isStepScheduled.hpp"
#include "acclib/moduleSystem/parseSlice.hpp"
#include "acclib/runControl/CheckpointControl.hpp"
#include "acclib/runControl/signal.hpp"
#include "acclib/types.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>

namespace acclib
{
    namespace detail
    {
        inline void printElapsedTime(char const* label, StopWatch& timer)
        {
            std::cout << label << timer.formatElapsed() << " = " << std::fixed << std::setprecision(3)
                      << (timer.getElapsedMs() / 1000.) << std::resetiosflags(std::ios::showbase) << " sec" << std::endl;
        }
    }

    template<unsigned DIM, typename CheckpointPolicy>
    SimulationDriver<DIM, CheckpointPolicy>::SimulationDriver() : author("")
    {
        tRun.markStart();
        tStartup.markStart();
    }

    template<unsigned DIM, typename CheckpointPolicy>
    SimulationDriver<DIM, CheckpointPolicy>::~SimulationDriver()
    {
        checkpointer.stopIntervalCheckpoints();
        tRun.markEnd();
        if(output)
            detail::printElapsedTime("full simulation time: ", tRun);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::triggerModules(uint32_t currentStep)
    {
        processStepSignals(currentStep);
        Environment<DIM>::get().ModuleConnector().triggerModules(currentStep);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::writeStepOutputs(uint32_t currentStep)
    {
        processStepSignals(currentStep);
        checkpointer.template dump<DIM>(currentStep);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::printStepTiming(
        StopWatch& computeTimer,
        StopWatch&,
        double& averageStepTime,
        uint32_t currentStep)
    {
        bool const printOnPercentStep = progress && (currentStep % reportEverySteps) == 0;
        bool const printOnStepPeriod
            = (stepReportEnabled && moduleSystem::isStepScheduled(stepReportSeq, currentStep));
        if(output && (printOnPercentStep || printOnStepPeriod))
        {
            computeTimer.markEnd();
            uint32_t stepsSinceProgress{currentStep - lastReportedStep};
            if(stepsSinceProgress == 0u)
            {
                stepsSinceProgress = 1u;
            }
            std::cout << std::setw(3)
                      << uint16_t(
                             static_cast<double>(currentStep)
                             / static_cast<double>(Environment<>::get().RunDescription().getStepCount()) * 100.)
                      << " % = " << std::setw(8) << currentStep << " | time elapsed:" << std::setw(25)
                      << computeTimer.formatElapsed() << " | avg time per step: "
                      << StopWatch::formatElapsedTime(averageStepTime / static_cast<double>(stepsSinceProgress)) << std::endl;
            std::cout.flush();

            lastReportedStep = currentStep;
            averageStepTime = 0.0;
        }
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::launchRun()
    {
        if(useDeviceDirect)
            Environment<>::get().enableDeviceDirectComm();

        signal::installSignalHandlers();

        checkpointer.startIntervalCheckpoints();

        uint64_t totalRankCount = Environment<DIM>::get().DomainDecomposer().getDeviceCounts().componentProduct();
        uint64_t rank = Environment<DIM>::get().DomainDecomposer().getLinearRank();

        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
        auto globalIdSource = std::make_shared<IdAllocator>("nextJobId", rank, totalRankCount);
        dc.share(globalIdSource);

        init();

        while(checkpointer.hasLoopRestartsLeft())
        {
            Environment<DIM>::get().GridPartition().setGlobalRegionOffset(NdVector<DIM>::create(0));
            resetEverything(0);
            uint32_t currentStep = restoreOrInitStep();
            Environment<>::get().RunDescription().setStepIndex(currentStep);

            Environment<>::get().ModuleConnector().simulationStartModules();

            eventHub::syncAllRanks(Environment<DIM>::get().DomainDecomposer().getCommLink().getCartComm());

            tStartup.markEnd();
            if(output)
                detail::printElapsedTime("initialization time: ", tStartup);

            StopWatch computeTimer;
            StopWatch stepTimer;
            double averageStepTime = 0.0;

            windowSlideCheck(currentStep);

            if(checkpointer.getRestartPhase() != runControl::RestartPhase::SUCCESS)
            {
                triggerModules(currentStep);
                writeStepOutputs(currentStep);
            }

            printStepTiming(computeTimer, stepTimer, averageStepTime, currentStep);


            while(currentStep < Environment<>::get().RunDescription().getStepCount())
            {
                stepTimer.markStart();
                advanceOneStep(currentStep);
                stepTimer.markEnd();
                averageStepTime += stepTimer.getElapsedMs();

                currentStep++;
                Environment<>::get().RunDescription().setStepIndex(currentStep);
                printStepTiming(computeTimer, stepTimer, averageStepTime, currentStep);

                windowSlideCheck(currentStep);
                triggerModules(currentStep);
                writeStepOutputs(currentStep);
            }

            MPI_Request globalBarrierRequest = MPI_REQUEST_NULL;
            REQUIRE_MPI_SUCCESS(
                MPI_Ibarrier(Environment<DIM>::get().DomainDecomposer().getCommLink().getCartComm(), &globalBarrierRequest));
            Manager::sharedInstance().awaitCondition(
                [&]() -> bool
                {
                    processStepSignals(currentStep);
                    MPI_Status barrierStatus;
                    int flag = 0;
                    REQUIRE_MPI_SUCCESS(MPI_Test(&globalBarrierRequest, &flag, &barrierStatus));
                    return flag != 0;
                });

            eventHub::currentTransactionEvent().awaitTaskDone();

            computeTimer.markEnd();

            if(output)
                detail::printElapsedTime("calculation  simulation time: ", computeTimer);

        }
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::pluginDeclareOptions(po::options_description& desc)
    {
            desc.add_options()
                ("steps,s", po::value<uint32_t>(&stepCount), "Simulation steps")
                ("percent,p", po::value<uint16_t>(&progress)->default_value(5),
                 "Print time statistics after p percent to stdout")
                ("reportScheduleText",po::value<std::string>(&reportScheduleText),
                "write progress [for each n-th step], plugin period syntax can be used here.")
                ("author", po::value<std::string>(&author)->default_value(std::string("")),
                 "The author that runs the simulation and is responsible for created output files")
                ("mpiDirect", po::value<bool>(&useDeviceDirect)->zero_tokens(),
                 "use device direct for MPI communication e.g. GPU direct");
        checkpointer.declareOptions(desc);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::pluginSetup()
    {
        Environment<>::get().RunDescription().setStepCount(stepCount);
        Environment<>::get().RunDescription().setAuthor(author);

        auto& runConfig = Environment<>::get().RunDescription();
        runConfig.setCheckpointEnabled(checkpointer.isCheckpointEnabled());
        runConfig.setCheckpointPath(checkpointer.getCheckpointFolder());

        computeProgressSteps();
        stepReportEnabled = !reportScheduleText.empty();
        if(stepReportEnabled)
            stepReportSeq = moduleSystem::stringToTimeSlices(reportScheduleText);

        output = (accessGridController().getRankInWorld() == 0);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::processStepSignals(uint32_t const currentStep)
    {
        Environment<>::get().Factory().template spawnStepJob<DIM>(currentStep, checkpointer, output);
    }

    template<unsigned DIM, typename CheckpointPolicy>
    void SimulationDriver<DIM, CheckpointPolicy>::computeProgressSteps()
    {
        if(progress == 0 || progress > 100)
            progress = 100;

        reportEverySteps
            = uint32_t(double(Environment<>::get().RunDescription().getStepCount()) / 100. * double(progress));
        if(reportEverySteps == 0)
            reportEverySteps = 1;
    }


    template class SimulationDriver<
        AXES1,
        runControl::CheckpointControl<runControl::CheckpointSupport::ACTIVE>>;
    template class SimulationDriver<
        AXES2,
        runControl::CheckpointControl<runControl::CheckpointSupport::ACTIVE>>;
    template class SimulationDriver<
        AXES3,
        runControl::CheckpointControl<runControl::CheckpointSupport::ACTIVE>>;
    template class SimulationDriver<
        AXES1,
        runControl::CheckpointControl<runControl::CheckpointSupport::DISABLED>>;
    template class SimulationDriver<
        AXES2,
        runControl::CheckpointControl<runControl::CheckpointSupport::DISABLED>>;
    template class SimulationDriver<
        AXES3,
        runControl::CheckpointControl<runControl::CheckpointSupport::DISABLED>>;
}
