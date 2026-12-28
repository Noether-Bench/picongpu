
#include "plasmasim/simulation/stage/ParticleSeeding.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/Manipulate.hpp"
#include "plasmasim/particles/manipulators/manipulators.hpp"
#include "plasmasim/param/particleFilters_param.hpp"
#include "plasmasim/param/speciesInitialization_param.hpp"

#include "plasmasim/particles/boundary/kinds/DiscardAllEdges.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/placement/detail/RealToMacroSplit.hpp"

#include <acclib/functor/Call.hpp>
#include <acclib/meta/IndexSweep.hpp>

#include <cstdint>

namespace plasmasim::simulation::stage
{
    namespace particles
    {
        template<typename T_SpeciesArg>
        struct OutOfBoundsCull
        {
            using ResolvedSpecies = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_SpeciesArg>;
            using PageType = typename ResolvedSpecies::PageType;

            HOST_INLINE void operator()(uint32_t const currentStep) const
            {
                DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                auto species = dc.get<ResolvedSpecies>(PageType::getName());
                plasmasim::particles::boundary::purgeOutsideParticles(*species, currentStep);
            }
        };

        struct OutOfBoundsCullAll
        {
            HOST_INLINE void operator()(uint32_t const currentStep) const
            {
                using PushableSpeciesList =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, particleMover<>>::type;
                meta::IndexSweep<PushableSpeciesList, OutOfBoundsCull<boost::mpl::_1>> purgeOutsideParticles;
                purgeOutsideParticles(currentStep);
            }
        };
    }

    void ParticleSeeding::operator()(uint32_t const step) const
    {
        meta::IndexSweep<plasmasim::particles::InitSequence, acclib::functor::Call<boost::mpl::_1>> initPipelineRunner;
        initPipelineRunner(step);
        particles::OutOfBoundsCullAll outOfBoundsCullAll;
        outOfBoundsCullAll(step);
    }

}
