
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"

namespace acclib
{
    namespace math
    {
        struct FourStageStepper
        {
            template<typename T_Callable, typename T_State, typename T_Clock>
            HOST_DEVICE_INLINE T_State
            operator()(T_Callable const derivativeFunctor, T_State const var, T_Clock const time, T_Clock const timeStepSize)
            {
                using DerivativeFunctorType = T_Callable;
                using VariableType = T_State;
                using ClockType = T_Clock;

                ClockType const halfStep = ClockType(0.5) * timeStepSize;
                ClockType const midTime = time + halfStep;

                auto const slopeAfter = [&](ClockType const at, ClockType const step, VariableType const& slope)
                { return VariableType(derivativeFunctor(at, var + step * slope)); };

                VariableType const k_1 = derivativeFunctor(time, var);
                VariableType const k_2 = slopeAfter(midTime, halfStep, k_1);
                VariableType const k_3 = slopeAfter(midTime, halfStep, k_2);
                VariableType const k_4 = slopeAfter(time + timeStepSize, timeStepSize, k_3);

                VariableType const diff
                    = timeStepSize / ClockType(6.) * (k_1 + ClockType(2.) * k_2 + ClockType(2.) * k_3 + k_4);

                VariableType const out = var + diff;
                return out;
            }
        };


    }
}
