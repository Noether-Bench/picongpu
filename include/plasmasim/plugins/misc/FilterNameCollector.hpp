
#pragma once

#include <string>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<typename T_Predicate>
            struct FilterNameCollector
            {
                void operator()(std::vector<std::string>& vector) const
                {
                    vector.emplace_back(T_Predicate::getName());
                }
            };

            template<typename T_ParticleGroup>
            struct SpeciesNameCollector
            {
                void operator()(std::vector<std::string>& vector) const
                {
                    vector.emplace_back(T_ParticleGroup::PageType::getName());
                }
            };

        }
    }
}
