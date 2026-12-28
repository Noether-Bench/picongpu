
#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/DerivedQuantities_iface.hpp"
#include "plasmasim/particles/traits/SpeciesSuitableForSolver.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            template<typename T_DerivedQuantity, typename T_Predicate>
            struct FilteredDerivedQuantity
            {
                using DerivedQuantity = T_DerivedQuantity;
                using Filter = T_Predicate;
            };
        }

        namespace traits
        {
            template<typename T_ParticleGroup, typename T_DerivedQuantity, typename T_Predicate>
            struct SpeciesSuitableForSolver<
                T_ParticleGroup,
                particleFieldDerivation::FilteredDerivedQuantity<T_DerivedQuantity, T_Predicate>>
            {
                using SuitableForDerivedQuantity =
                    typename particles::traits::SpeciesSuitableForSolver<T_ParticleGroup, T_DerivedQuantity>::type;
                using SuitableForFilter =
                    typename particles::traits::SpeciesSuitableForSolver<T_ParticleGroup, T_Predicate>::type;
                using type = acclib::mp_and<SuitableForDerivedQuantity, SuitableForFilter>;
            };
        }
    }
}
