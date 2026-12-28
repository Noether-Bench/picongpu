
#pragma once

#include "plasmasim/particles/filter/OneInputInterface_iface.hpp"

#include <acclib/particles/IdAllocator.hpp>

#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<typename T_Predicate>
            struct RunIfFilterMatches
            {
                template<typename T_Operation, typename... T_Args>
                void operator()(
                    std::string const& requestedFilter,
                    uint32_t const currentStep,
                    acclib::IdCounter idCounter,
                    T_Operation const perFilterOperation) const
                {
                    if(requestedFilter == T_Predicate::getName())
                        perFilterOperation(particles::filter::OneInputInterface<T_Predicate>{currentStep, idCounter});
                }
            };
        }
    }
}
