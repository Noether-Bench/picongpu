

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
            struct IfDomainFractionParamFirstQuarter
            {
                static constexpr scalar_X lowerBound = 0.0;
                static constexpr scalar_X upperBound = 0.25;
                static constexpr uint32_t dimension = 1u;

                static constexpr char const* name = "lowerQuarterYPosition";
            };

            using FirstQuarterYFilter
                = filter::DomainFractionFilter<IfDomainFractionParamFirstQuarter>;

            struct IfDomainFractionParamCentralHalf
            {
                static constexpr scalar_X lowerBound = 0.25;
                static constexpr scalar_X upperBound = 0.75;
                static constexpr uint32_t dimension = 1u;

                static constexpr char const* name = "middleHalfYPosition";
            };

            using CentralHalfYFilter = filter::DomainFractionFilter<IfDomainFractionParamCentralHalf>;

            struct IfDomainFractionParamLastQuarter
            {
                static constexpr scalar_X lowerBound = 0.75;
                static constexpr scalar_X upperBound = 1.0;
                static constexpr uint32_t dimension = 1u;

                static constexpr char const* name = "upperQuarterYPosition";
            };

            using LastQuarterYFilter
                = filter::DomainFractionFilter<IfDomainFractionParamLastQuarter>;

            using ParticleFilterSet
                = MakeList_t<All, FirstQuarterYFilter, CentralHalfYFilter, LastQuarterYFilter>;

        }

        namespace traits
        {
        }
    }
}
