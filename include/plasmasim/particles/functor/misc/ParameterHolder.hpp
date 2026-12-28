
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace functor
        {
            namespace misc
            {
                template<typename T_StepSettings>
                struct ParameterHolder
                {
                    using Parameters = T_StepSettings;

                    HOST_INLINE ParameterHolder() : m_settings(parameters())
                    {
                    }

                    static Parameters& parameters()
                    {
                        static auto sharedSettings = Parameters{};
                        return sharedSettings;
                    }

                protected:
                    T_StepSettings m_settings;
                };

            }
        }
    }
}
