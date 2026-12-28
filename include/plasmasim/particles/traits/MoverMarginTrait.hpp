
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/FieldGatherSchemeTrait.hpp"
#include "plasmasim/particles/traits/ParticleMoverTrait.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <boost/mpl/apply.hpp>

namespace plasmasim
{
    namespace traits
    {
        template<
            typename T_ParticleGroup,
            typename T_LowerMarginTrait = traits::LowerExtentOf<traits::ParticleMoverTrait<boost::mpl::_1>>,
            typename T_UpperMarginTrait = traits::UpperExtentOf<traits::ParticleMoverTrait<boost::mpl::_1>>>
        struct MoverMarginTrait
        {
            using SumLowerMargins = acclib::math::CT::
                add<traits::LowerExtentOf<traits::FieldGatherSchemeTrait<boost::mpl::_1>>, T_LowerMarginTrait>;
            using LowerHalo = typename boost::mpl::apply<SumLowerMargins, T_ParticleGroup>::type;

            using SumUpperMargins
                = acclib::math::CT::add<UpperExtentOf<traits::FieldGatherSchemeTrait<boost::mpl::_1>>, T_UpperMarginTrait>;
            using UpperHalo = typename boost::mpl::apply<SumUpperMargins, T_ParticleGroup>::type;
        };

        template<typename T_ParticleGroup>
        struct LowerMoverMarginTrait
        {
            using type = typename traits::MoverMarginTrait<T_ParticleGroup>::LowerHalo;
        };

        template<typename T_ParticleGroup>
        struct UpperMoverMarginTrait
        {
            using type = typename traits::MoverMarginTrait<T_ParticleGroup>::UpperHalo;
        };

        template<typename T_ParticleGroup, typename T_Integrator>
        struct LowerMarginForMover
        {
            using type = typename traits::MoverMarginTrait<
                T_ParticleGroup,
                typename traits::LowerExtentOf<T_Integrator>::type,
                typename traits::UpperExtentOf<T_Integrator>::type>::LowerHalo;
        };

        template<typename T_ParticleGroup, typename T_Integrator>
        struct UpperMarginForMover
        {
            using type = typename traits::MoverMarginTrait<
                T_ParticleGroup,
                typename LowerExtentOf<T_Integrator>::type,
                typename traits::UpperExtentOf<T_Integrator>::type>::UpperHalo;
        };

    }
}
