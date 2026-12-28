
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <boost/mpl/and.hpp>
#include <boost/mpl/bool.hpp>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<typename T_ParticleGroup, typename T_Predicate = particles::filter::All>
            struct SpeciesWithFilter
            {
                using Filter = T_Predicate;
                using Species = T_ParticleGroup;

                static std::string getName()
                {
                    return Species::PageType::getName() + "_" + Filter::getName();
                }
            };

            template<typename T_ParticleGroup>
            struct SpeciesWithAllFilter
            {
                using Filter = particles::filter::All;
                using Species = T_ParticleGroup;

                static std::string getName()
                {
                    return Species::PageType::getName();
                }
            };

            namespace filterEligibility
            {
                template<typename T_ParticleGroupFilter>
                using IsSuitable = std::bool_constant<
                    particles::traits::SpeciesSuitableForSolver<
                        typename T_ParticleGroupFilter::Species,
                        typename T_ParticleGroupFilter::Filter>::type::value
                    && T_ParticleGroupFilter::Filter::isRepeatable>;
            }

        }
    }
}
