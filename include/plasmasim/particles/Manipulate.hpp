
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/meta/IndexSweep.hpp>
#include <acclib/meta/conversion/WrapInList.hpp>
#include <acclib/particles/algorithm/SpeciesApplyLoop.hpp>
#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include <boost/mpl/apply.hpp>
#include <boost/mpl/placeholders.hpp>

#include <cstdint>
#include <type_traits>

namespace plasmasim
{
    namespace particles
    {
        namespace detail
        {
            template<typename T_Modifier, typename T_ParticleGroup, typename T_Predicate>
            struct FilteredUnaryApplier
            {
            private:
                using Species = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_ParticleGroup>;
                using SpeciesOperator = typename boost::mpl::apply1<T_Modifier, Species>::type;
                using ParticleSelector = typename boost::mpl::apply1<T_Predicate, Species>::type;

            public:
                using type = manipulators::OneInputInterface<SpeciesOperator, ParticleSelector>;
            };
        }

        template<
            typename T_Modifier,
            typename T_ParticleGroup = boost::mpl::_1,
            typename T_Predicate = filter::All,
            typename T_Region = std::integral_constant<uint32_t, INNER + OUTER>>
        struct Manipulate
            : public acclib::particles::algorithm::SpeciesApplyLoop<
                  acclib::particles::meta::LookupByNameOrType<AllSpeciesList, T_ParticleGroup>,
                  detail::FilteredUnaryApplier<T_Modifier, T_ParticleGroup, T_Predicate>,
                  T_Region::value>
        {
        };

        template<typename T_Modifier, typename T_ParticleGroup, typename T_Predicate, uint32_t T_region>
        void manipulate(uint32_t const currentStep)
        {
            using SpeciesSet = acclib::WrapInList<T_ParticleGroup>;
            using Functor
                = Manipulate<T_Modifier, boost::mpl::_1, T_Predicate, std::integral_constant<uint32_t, T_region>>;
            acclib::meta::IndexSweep<SpeciesSet, Functor> visitPtcls;
            visitPtcls(currentStep);
        }

        template<typename T_Modifier, typename T_ParticleGroup, typename T_RegionTilerFactory, typename T_Predicate>
        void manipulate(uint32_t const currentStep, T_RegionTilerFactory const& regionTilerFactory)
        {
            using SpeciesSet = acclib::WrapInList<T_ParticleGroup>;
            using Functor = Manipulate<T_Modifier, boost::mpl::_1, T_Predicate>;
            acclib::meta::IndexSweep<SpeciesSet, Functor> visitPtcls;
            visitPtcls(currentStep, regionTilerFactory);
        }


    }
}
