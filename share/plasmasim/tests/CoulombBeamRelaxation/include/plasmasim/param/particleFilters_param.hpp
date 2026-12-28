

#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/CarriesIdentifiers.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            struct IfDomainFractionParamFirstThirdX
            {
                static constexpr scalar_X lowerBound = 0.0;
                static constexpr scalar_X upperBound = 1.0_X / 3.0_X;
                static constexpr uint32_t dimension = 0u;

                static constexpr char const* name = "lowerXPosition";
            };

            using FirstThirdXFilter = filter::DomainFractionFilter<IfDomainFractionParamFirstThirdX>;

            struct IfDomainFractionParamCentralThirdX
            {
                static constexpr scalar_X lowerBound = 1.0_X / 3.0_X;
                static constexpr scalar_X upperBound = 2.0_X / 3.0_X;
                static constexpr uint32_t dimension = 0u;

                static constexpr char const* name = "middleXPosition";
            };

            using CentralThirdXFilter = filter::DomainFractionFilter<IfDomainFractionParamCentralThirdX>;

            struct IfDomainFractionParamLastThirdX
            {
                static constexpr scalar_X lowerBound = 2.0_X / 3.0_X;
                static constexpr scalar_X upperBound = 1.0;
                static constexpr uint32_t dimension = 0u;

                static constexpr char const* name = "upperXPosition";
            };

            using LastThirdXFilter = filter::DomainFractionFilter<IfDomainFractionParamLastThirdX>;

            using ParticleFilterSet = MakeList_t<All, FirstThirdXFilter, CentralThirdXFilter, LastThirdXFilter>;

        }

        namespace traits
        {
        }
    }
}
