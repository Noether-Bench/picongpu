

#pragma once

#include "acclib/moduleSystem/ITriggerable.hpp"

#include <boost/program_options/options_description.hpp>

#include <stdexcept>
#include <string>

namespace acclib
{
    namespace po = boost::program_options;

    class ModuleException : public std::runtime_error
    {
    public:
        ModuleException(char const* message) : std::runtime_error(message)
        {
        }

        ModuleException(std::string message) : std::runtime_error(message.c_str())
        {
        }
    };

    class IModule : public ITriggerable
    {
    public:
        IModule() = default;

        ~IModule() override = default;

        virtual void load()
        {
            pluginSetup();
            loaded = true;
        }

        virtual void markUnloaded()
        {
            pluginRelease();
            loaded = false;
        }

        bool isAttached()
        {
            return loaded;
        }

        virtual void checkpoint(uint32_t currentStep, std::string const checkpointFolder) = 0;

        virtual void restart(uint32_t restartIteration, std::string const resumeFolder) = 0;

        virtual void onSimulationBegin()
        {
        }

        virtual void pluginDeclareOptions(po::options_description& desc) = 0;

        virtual std::string pluginDisplayName() const = 0;

        virtual void onParticleExit(std::string const&  , int32_t const  )
        {
        }

        uint32_t getLastSaveStep() const
        {
            return lastSaveStep;
        }

        void setLastSaveStep(uint32_t currentStep)
        {
            lastSaveStep = currentStep;
        }

    protected:
        virtual void pluginSetup()
        {
        }

        virtual void pluginRelease()
        {
        }

        bool loaded{false};
        uint32_t lastSaveStep{0};
    };
}
