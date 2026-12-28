
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include <memory>

namespace plasmasim
{
    namespace particles
    {
        template<typename T_SpeciesArg>
        struct ZeroAttributes
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            void operator()()
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto species = dc.get<ResolvedSpecies>(PageType::getName());
                species = nullptr;
            }
        };

        template<typename T_SpeciesArg>
        struct InvokeReset
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            HOST_INLINE void operator()(uint32_t const currentStep)
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto species = dc.get<ResolvedSpecies>(PageType::getName());
                species->reset(currentStep);
            }
        };
    }
}
