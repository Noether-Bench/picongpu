
#pragma once

// devcheck overlay of the CoulombEquilibration test setup: constant Coulomb logarithms, no collider diagnostics

#include "plasmasim/particles/binaryScatter/collision_iface.hpp"

#ifndef PARAM_COULOMB_PRECISION
#    define PARAM_COULOMB_PRECISION scalar_64
#endif

#ifndef PARAM_ADAPTIVE_LOG_INTER
#    define PARAM_ADAPTIVE_LOG_INTER 0
#endif
#ifndef PARAM_ADAPTIVE_LOG_INTRA
#    define PARAM_ADAPTIVE_LOG_INTRA 0
#endif
namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace precision
            {
                using float_CLSN = PARAM_COULOMB_PRECISION;
            }

#if (PARAM_ADAPTIVE_LOG_INTER == 1 || PARAM_ADAPTIVE_LOG_INTRA == 1)
            using ScreeningSpeciesSeq = AllSpeciesList;
#else
            using ScreeningSpeciesSeq = MakeList_t<>;
#endif
            constexpr bool printScreeningRadius = true;


            struct InterLogParams
            {
                static constexpr scalar_X logTerm = 5.0_X;
            };

            struct IntraLogParams
            {
                static constexpr scalar_X logTerm = 1000.0_X;
            };

            using CrossPairs = MakeList_t<RangePair<SpeciesElectron, IonSpecies>>;
            using SelfPairs = MakeList_t<RangePair<SpeciesElectron, SpeciesElectron>, RangePair<IonSpecies, IonSpecies>>;

#if (PARAM_ADAPTIVE_LOG_INTER == 1)
            using InterScatter = CollisionOperator<lorentzPairs::LorentzPairScatterDynamicLog<true>, CrossPairs>;
#else
            using InterScatter = CollisionOperator<lorentzPairs::LorentzPairScatterConstLog<InterLogParams, false>, CrossPairs, UniformPredicatePair<filter::All>>;
#endif
#if (PARAM_ADAPTIVE_LOG_INTRA == 1)
            using IntraScatter = CollisionOperator<lorentzPairs::LorentzPairScatterDynamicLog<true>, SelfPairs>;
#else
            using IntraScatter = CollisionOperator<lorentzPairs::LorentzPairScatterConstLog<IntraLogParams, false>, SelfPairs>;
#endif
            using ColliderList = acclib::mp_list<IntraScatter, InterScatter>;

            constexpr uint32_t cellListBatchSize = NOMINAL_PARTICLES_PER_VOXEL;

        }
    }
}
