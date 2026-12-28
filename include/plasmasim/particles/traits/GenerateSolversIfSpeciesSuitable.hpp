
#pragma once

#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

#include <acclib/meta/conversion/WrapInList.hpp>

#include <boost/mpl/apply.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace traits
        {
            template<typename T_Scheme, typename T_SpeciesList, typename T_Suitable = T_Scheme>
            struct GenerateSolversIfSpeciesSuitable
            {
                using CandidateSpecies = acclib::WrapInList<T_SpeciesList>;

                using FieldUpdater = T_Scheme;

                template<typename T>
                using Predicate = typename particles::traits::SpeciesSuitableForSolver<T, T_Suitable>::type;
                using SeqSuitableSpecies = acclib::mp_copy_if<CandidateSpecies, Predicate>;

                template<typename T>
                using Op = typename boost::mpl::apply1<FieldUpdater, T>::type;
                using type = acclib::mp_transform<Op, SeqSuitableSpecies>;
            };
        }
    }
}
