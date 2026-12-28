
#pragma once

#include "plasmasim/particles/filter/All.hpp"

#include <acclib/meta/RangePair.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            template<typename T_ParticleFirst, typename T_Population1>
            using RangePair = acclib::meta::RangePair<T_ParticleFirst, T_Population1>;

            template<typename T_Predicate0, typename T_Selector1>
            using PredicatePair = acclib::meta::RangePair<T_Predicate0, T_Selector1>;

            template<typename T_Predicate>
            using UniformPredicatePair = acclib::meta::RangePair<T_Predicate, T_Predicate>;

            template<
                typename T_CollisionOp,
                typename T_ParticlePairSet,
                typename T_PredicatePair = UniformPredicatePair<filter::All>>
            struct CollisionOperator
            {
                using Functor = T_CollisionOp;
                using ParticlePairSet = T_ParticlePairSet;
                using PredicatePair = T_PredicatePair;
            };
        }
    }
}
