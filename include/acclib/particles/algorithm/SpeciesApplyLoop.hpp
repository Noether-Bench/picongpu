
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/functor/Interface.hpp"
#include "acclib/particles/algorithm/IndexSweep.hpp"
#include "acclib/particles/page_types.hpp"

#include <cstdint>
#include <utility>

namespace acclib
{
    namespace particles
    {
        namespace algorithm
        {
            template<typename T_ParticleGroupOperator, typename T_FunctorFactory, uint32_t T_region = INNER + OUTER>
            struct SpeciesApplyLoop
            {
                HOST_INLINE void operator()(uint32_t const currentStep)
                {
                    using Species = typename T_ParticleGroupOperator::type;
                    using PageType = typename Species::PageType;
                    using UnaryOpInstance = acclib::functor::Interface<typename T_FunctorFactory::type, 1u, void>;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto globalIdSource = dc.get<IdAllocator>("nextJobId");
                    auto species = dc.get<Species>(PageType::getName());
                    visitPtcls<T_region>(*species, UnaryOpInstance(currentStep, globalIdSource->getDeviceCounter()));
                }

                template<typename T_RegionTilerFactory>
                HOST_INLINE void operator()(uint32_t const currentStep, T_RegionTilerFactory const& regionTilerFactory)
                {
                    using Species = typename T_ParticleGroupOperator::type;
                    using PageType = typename Species::PageType;
                    using UnaryOpInstance = acclib::functor::Interface<typename T_FunctorFactory::type, 1u, void>;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto globalIdSource = dc.get<IdAllocator>("nextJobId");
                    auto species = dc.get<Species>(PageType::getName());
                    visitPtcls(*species, UnaryOpInstance(currentStep, globalIdSource->getDeviceCounter()), regionTilerFactory);
                }
            };

        }
    }
}
