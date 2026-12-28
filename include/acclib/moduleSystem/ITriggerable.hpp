

#pragma once

#include <cstdint>

namespace acclib
{
    class ITriggerable
    {
    protected:
        uint32_t lastTriggerStep{0};

    public:
        ITriggerable() = default;

        virtual ~ITriggerable() = default;

        virtual void notify(uint32_t currentStep) = 0;

        uint32_t getLastTriggerStep() const
        {
            return lastTriggerStep;
        }

        void setLastTriggerStep(uint32_t currentStep)
        {
            lastTriggerStep = currentStep;
        }
    };
}
