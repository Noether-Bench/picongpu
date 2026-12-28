

#pragma once

#include "acclib/Environment.hpp"
#include "acclib/filesystem.hpp"
#include "acclib/mappings/simulation/Filesystem.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"
#include "acclib/moduleSystem/Slice.hpp"
#include "acclib/moduleSystem/isStepScheduled.hpp"
#include "acclib/moduleSystem/parseSlice.hpp"
#include "acclib/runControl/signal.hpp"
#include "acclib/types.hpp"
#include "acclib/runControl/RestartPhase.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <condition_variable>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace acclib::runControl
{
    enum class CheckpointSupport
    {
        DISABLED,
        ACTIVE
    };

    template<CheckpointSupport checkpointAvailable>
    struct CheckpointControl;

    template<>
    struct CheckpointControl<CheckpointSupport::ACTIVE>
    {
        using TimeSliceSeq = std::vector<moduleSystem::Slice>;

        void declareOptions(po::options_description& desc)
        {
            desc.add_options()
                ("checkpoint.restart.loop", po::value<uint32_t>(&loopRestarts)->default_value(0),
                "Number of times to restart the simulation after simulation has finished (for presentations). "
                "Note: does not yet work with all plugins, see issue #1305")
                ("checkpoint.restart", po::value<RestartPhase>(&restartPhase)->zero_tokens()->implicit_value(RestartPhase::FORCE, "FORCE"),
                    "Restart simulation from a checkpoint. Requires a valid checkpoint.")
                ("checkpoint.tryRestart", po::value<RestartPhase>(&restartPhase)->zero_tokens()->implicit_value(RestartPhase::TRY, "TRY"),
                    "Try to restart if a checkpoint is available else start the simulation from scratch.")
                ("checkpoint.restart.directory", po::value<std::string>(&resumeFolder)->default_value(resumeFolder),
                    "Directory containing savedSteps for a restart")
                ("checkpoint.restart.step", po::value<int32_t>(&restartIteration),
                    "RestartWriter step to restart from")
                ("checkpoint.period", po::value<std::string>(&stepIntervalSpec),
                    "Period for checkpoint creation [interval(s) based on steps]")
                ("checkpoint.timePeriod", po::value<std::uint64_t>(&checkpointIntervalMinutes),
                    "Time periodicFlags checkpoint creation [period in minutes]")
                ("checkpoint.directory", po::value<std::string>(&checkpointFolder)->default_value(checkpointFolder),
                    "Directory for savedSteps");
        }

        void scheduleCheckpoint(uint32_t stepToSave)
        {
            checkpointSlices.push_back(moduleSystem::Slice(stepToSave, stepToSave));
        }

        template<unsigned DIM>
        void dump(uint32_t currentStep)
        {
            if(moduleSystem::isStepScheduled(checkpointSlices, currentStep))
            {
                DomainDecomposer<DIM>& gc = Environment<DIM>::get().DomainDecomposer();

                eventHub::syncAllRanks(gc.getCommLink().getCartComm());

                if(savedCheckpointCount == 0 && gc.getRankInWorld() == 0)
                {
                    acclib::Filesystem::get().makeSharedDirectory(checkpointFolder);
                }

                Environment<DIM>::get().ModuleConnector().saveModules(currentStep, checkpointFolder);

                eventHub::syncAllRanks(gc.getCommLink().getCartComm());

                alpaka::wait(manager::Device<AcceleratorDevice>::get().current());

                if(gc.getRankInWorld() == 0)
                {
                    appendSavedStep(currentStep);
                }
                savedCheckpointCount++;
            }
        }

        bool hasLoopRestartsLeft()
        {
            static uint32_t loopRestartsDone = 0;
            if(loopRestartsDone <= loopRestarts)
            {
                loopRestartsDone++;
                return true;
            }
            return false;
        }

        void startIntervalCheckpoints()
        {
            checkpointSlices = moduleSystem::stringToTimeSlices(stepIntervalSpec);

            if(checkpointIntervalMinutes != 0)
                intervalTimerThread = std::thread(
                    [&, this]()
                    {
                        std::unique_lock<std::mutex> lk(this->timerMutex);
                        while(timerStopSignal.wait_until(
                                  lk,
                                  std::chrono::system_clock::now() + std::chrono::minutes(checkpointIntervalMinutes))
                              == std::cv_status::timeout)
                        {
                            signal::detail::countCheckpointSignal(1);
                        }
                    });
        }

        void stopIntervalCheckpoints()
        {
            {
                std::unique_lock<std::mutex> lk(this->timerMutex);
                timerStopSignal.notify_all();
            }
            if(intervalTimerThread.joinable())
                intervalTimerThread.join();
        }

        bool prepareRestart(uint32_t& step)
        {
            if(restartPhase != RestartPhase::TRY && restartPhase != RestartPhase::FORCE)
            {
                return false;
            }
            std::vector<uint32_t> savedSteps = readSavedSteps();

            if(restartIteration < 0)
            {
                if(savedSteps.empty())
                {
                    if(restartPhase == RestartPhase::FORCE)
                    {
                        throw std::runtime_error(
                            "Restart failed. No savedSteps found and no '--checkpoint.restart.step' provided.");
                    }
                    restartPhase = RestartPhase::FAILED;
                    return false;
                }
                restartIteration = savedSteps.back();
            }

            auto const savedStepIt = std::find(savedSteps.crbegin(), savedSteps.crend(), restartIteration);
            if(savedStepIt == savedSteps.crend())
            {
                if(restartPhase == RestartPhase::FORCE)
                {
                    throw std::runtime_error(
                        "Restart failed. RestartWriter for step " + std::to_string(restartIteration) + " not found.");
                }
                restartPhase = RestartPhase::FAILED;
                return false;
            }

            restartPhase = RestartPhase::SUCCESS;
            return true;
        }

        [[nodiscard]] RestartPhase getRestartPhase() const
        {
            return restartPhase;
        }

        [[nodiscard]] int32_t getResumeStep() const
        {
            return restartIteration;
        }

        [[nodiscard]] std::string const& getRestartPath() const
        {
            return resumeFolder;
        }

        [[nodiscard]] std::string const& getCheckpointFolder() const
        {
            return checkpointFolder;
        }

        [[nodiscard]] bool isCheckpointEnabled() const
        {
            return !stepIntervalSpec.empty() || checkpointIntervalMinutes != 0u;
        }

    private:
        uint32_t loopRestarts{0};

        std::string stepIntervalSpec;

        TimeSliceSeq checkpointSlices;

        std::uint64_t checkpointIntervalMinutes = 0u;
        std::thread intervalTimerThread;

        std::condition_variable timerStopSignal;
        std::mutex timerMutex;

        std::string checkpointFolder{"savedSteps"};

        uint32_t savedCheckpointCount{0};

        int32_t restartIteration{-1};

        std::string resumeFolder{"savedSteps"};

        static constexpr std::string_view CHECKPOINT_INDEX_FILE{"savedSteps.txt"};

        RestartPhase restartPhase{RestartPhase::DISABLED};

        void appendSavedStep(uint32_t const savedStep)
        {
            filesystemApi::path const checkpointIndexPath = filesystemApi::path(checkpointFolder) / CHECKPOINT_INDEX_FILE;

            std::ofstream file(checkpointIndexPath, std::ofstream::app);

            if(!file)
            {
                throw std::runtime_error("Failed to write checkpoint master file: " + checkpointIndexPath.string());
            }

            file << savedStep << '\n';
            if(!file)
            {
                throw std::runtime_error("Failed to append step to checkpoint master file: " + checkpointIndexPath.string());
            }
        }

        std::vector<uint32_t> readSavedSteps()
        {
            std::vector<uint32_t> savedSteps;

            filesystemApi::path const checkpointIndexPath = filesystemApi::path(resumeFolder) / CHECKPOINT_INDEX_FILE;

            if(!filesystemApi::exists(checkpointIndexPath))
            {
                return savedSteps;
            }

            std::ifstream file(checkpointIndexPath);
            if(!file)
            {
                std::cerr << "Warning: Could not open checkpoint master file: " << checkpointIndexPath << std::endl;
                return savedSteps;
            }

            std::string line;
            while(std::getline(file, line))
            {
                if(line.empty())
                {
                    continue;
                }

                uint32_t step;
                auto const [ptr, ec] = std::from_chars(line.data(), line.data() + line.size(), step);
                if (!(ec == std::errc{} && ptr == line.data() + line.size())) {
                    std::cerr << "Warning: checkpoint master file contains invalid data (" << line << ")" << std::endl;
                } else {
                    savedSteps.push_back(step);
                }
            }
            if(file.bad())
            {
                std::cerr << "Warning: error while reading checkpoint master file: " << checkpointIndexPath << std::endl;
            }

            return savedSteps;
        }
    };

    template<>
    struct CheckpointControl<CheckpointSupport::DISABLED>
    {
        using TimeSliceSeq = std::vector<moduleSystem::Slice>;

        void declareOptions(po::options_description& desc)
        {
            desc.add_options()(
                "checkpoint.restart.loop",
                po::value<uint32_t>(&loopRestarts)->default_value(0),
                "Number of times to restart the simulation after simulation has finished (for presentations). "
                "Note: does not yet work with all plugins, see issue #1305");
        }

        void scheduleCheckpoint(uint32_t stepToSave)
        {
            std::cout << "CheckpointControl is disabled, no checkpoint will be created." << std::endl;
        }

        template<unsigned DIM>
        void dump(uint32_t currentStep)
        {
        }

        bool hasLoopRestartsLeft()
        {
            static uint32_t loopRestartsDone = 0;
            if(loopRestartsDone <= loopRestarts)
            {
                loopRestartsDone++;
                return true;
            }
            return false;
        }

        void startIntervalCheckpoints()
        {
        }

        void stopIntervalCheckpoints()
        {
        }

        bool prepareRestart(uint32_t& step)
        {
            return false;
        }

        [[nodiscard]] RestartPhase getRestartPhase() const
        {
            return restartPhase;
        }

        [[nodiscard]] int32_t getResumeStep() const
        {
            return restartIteration;
        }

        [[nodiscard]] std::string const& getRestartPath() const
        {
            return resumeFolder;
        }

        [[nodiscard]] std::string const& getCheckpointFolder() const
        {
            return checkpointFolder;
        }

        [[nodiscard]] bool isCheckpointEnabled() const
        {
            return false;
        }

    private:
        uint32_t loopRestarts{0};

        RestartPhase restartPhase{RestartPhase::DISABLED};

        int32_t restartIteration{-1};

        std::string checkpointFolder{"savedSteps"};

        std::string resumeFolder{"savedSteps"};
    };

}
