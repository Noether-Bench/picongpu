
#pragma once

#include "plasmasim/param/particleFilters_param.hpp"
#include "plasmasim/particles/binaryScatter/collision_iface.hpp"
#include "plasmasim/plugins/misc/SpeciesWithFilter.hpp"

#include <acclib/meta/conversion/ListOfTypes.hpp>


#ifndef PARAM_ADAPTIVE_LOG
#    define PARAM_ADAPTIVE_LOG 0
#endif

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace precision
            {
                using float_CLSN = scalar_64;
            }

            using namespace plasmasim::plugins;

#if (PARAM_ADAPTIVE_LOG == 1)
            using ScreeningSpeciesSeq = MakeList_t<
                misc::SpeciesWithFilter<IonsDense, filter::FirstThirdXFilter>,
                misc::SpeciesWithFilter<ElectronsDense, filter::FirstThirdXFilter>,
                misc::SpeciesWithFilter<IonsSparse, filter::CentralThirdXFilter>,
                misc::SpeciesWithFilter<ElectronsDense, filter::CentralThirdXFilter>,
                misc::SpeciesWithFilter<ElectronsSparse, filter::LastThirdXFilter>,
                misc::SpeciesWithFilter<IonsDense, filter::LastThirdXFilter>>;
#else
            using ScreeningSpeciesSeq = MakeList_t<>;
#endif
            constexpr bool printScreeningRadius = true;



            struct Params
            {
                static constexpr scalar_X logTerm = 3.0_X;
            };

#if (PARAM_ADAPTIVE_LOG == 1)
            using ScatterFunctor = lorentzPairs::LorentzPairScatterDynamicLog<true>;
#else
            using ScatterFunctor = lorentzPairs::LorentzPairScatterConstLog<Params, true>;
#endif

            using ColliderList = acclib::mp_list<
                CollisionOperator<ScatterFunctor, MakeList_t<RangePair<ElectronsDense, IonsDense>>, UniformPredicatePair<filter::FirstThirdXFilter>>,
                CollisionOperator<
                    ScatterFunctor,
                    MakeList_t<RangePair<ElectronsDense, IonsSparse>>,
                    UniformPredicatePair<filter::CentralThirdXFilter>>,
                CollisionOperator<
                    ScatterFunctor,
                    MakeList_t<RangePair<ElectronsSparse, IonsDense>>,
                    UniformPredicatePair<filter::LastThirdXFilter>>>;

            constexpr uint32_t cellListBatchSize = NOMINAL_PARTICLES_PER_VOXEL;
        }
    }
}
