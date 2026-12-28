

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/particles/Identifier.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            namespace param
            {
                struct DomainFractionFilter
                {
                    static constexpr scalar_X lowerBound = 0.0;
                    static constexpr scalar_X upperBound = 1.0;
                    static constexpr uint32_t dimension = 0;

                    static constexpr char const* name = "relativeGlobalDomainPosition";
                };
            }

            template<typename T_Settings = param::DomainFractionFilter>
            struct DomainFractionFilter;

        }

        namespace traits
        {
            template<typename T_ParticleGroup, typename T_Settings>
            struct SpeciesSuitableForSolver<T_ParticleGroup, filter::DomainFractionFilter<T_Settings>>
            {
                using type = typename acclib::traits::
                    CarriesIdentifiers<typename T_ParticleGroup::PageType, MakeList_t<cellInTile>>::type;
            };
        }
    }
}
