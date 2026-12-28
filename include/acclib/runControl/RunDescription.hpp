
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/types.hpp"

#include <string>

namespace acclib
{
    namespace runControl
    {
        class RunDescription
        {
        public:
            std::string getAuthorName()
            {
                return author;
            }

            void setAuthor(std::string const setAuthor)
            {
                this->author = setAuthor;
            }

            uint32_t getStepCount()
            {
                return stepCount;
            }

            void setStepCount(uint32_t const setStepCount)
            {
                stepCount = setStepCount;
            }

            uint32_t getStepIndex()
            {
                return currentStep;
            }

            bool isCheckpointEnabled() const
            {
                return checkpointEnabled;
            }

            void setCheckpointEnabled(bool const value)
            {
                checkpointEnabled = value;
            }

            std::string const& getCheckpointPath() const
            {
                return checkpointFolder;
            }

            void setCheckpointPath(std::string const& value)
            {
                checkpointFolder = value;
            }

            void setStepIndex(uint32_t const setStepIndex)
            {
                currentStep = setStepIndex;
            }

        protected:
            std::string author;

            uint32_t stepCount{0};

            uint32_t currentStep{0};

            bool checkpointEnabled{false};

            std::string checkpointFolder{"savedSteps"};

        private:
            friend struct detail::Environment;

            static RunDescription& sharedInstance()
            {
                static RunDescription instance;
                return instance;
            }

            RunDescription() : author("")
            {
            }
        };

    }
}
