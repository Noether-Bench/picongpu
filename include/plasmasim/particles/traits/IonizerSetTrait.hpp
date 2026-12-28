
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/meta/TypeAccessors.hpp>
#include <acclib/meta/conversion/TransformList.hpp>
#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

#include <boost/mpl/apply.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace traits
        {
            template<typename T_SpeciesArg>
            struct IonizerSetTrait
            {
                using ResolvedSpecies = T_SpeciesArg;
                using PageType = typename ResolvedSpecies::PageType;

                using ResolvedIonizerFlag = typename acclib::traits::FlagTypeLookup<PageType, ionizationModels<>>::type;

                using ResolvedIonizerSet = typename acclib::traits::AliasUnwrap<ResolvedIonizerFlag>::type;

                using type = typename acclib::TransformList<
                    ResolvedIonizerSet,
                    boost::mpl::apply1<boost::mpl::_1, ResolvedSpecies>,
                    acclib::meta::accessors::Type<>>::type;
            };

        }
    }
}
