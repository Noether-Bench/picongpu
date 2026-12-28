
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/CrossSpeciesCollision.hpp"
#include "plasmasim/particles/binaryScatter/SameSpeciesCollision.hpp"

#include <acclib/particles/meta/LookupByNameOrType.hpp>

#include <boost/mpl/apply.hpp>

#include <cstdio>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace detail
            {
                template<
                    typename T_CollisionOp,
                    typename T_PredicatePair,
                    typename T_BasePopulation,
                    typename T_PeerPopulation,
                    uint32_t colliderIndex,
                    uint32_t pairIndex>
                struct PeerPairRunner
                {
                    void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep)
                    {
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                        DoCrossSpeciesCollision<
                            T_CollisionOp,
                            T_PredicatePair,
                            T_BasePopulation,
                            T_PeerPopulation,
                            colliderIndex,
                            pairIndex>{}(memPool, currentStep, globalIdSource->getDeviceCounter());
                    }
                };

                template<
                    typename T_CollisionOp,
                    typename T_PredicatePair,
                    typename T_ParticleGroup,
                    uint32_t colliderIndex,
                    uint32_t pairIndex>
                struct PeerPairRunner<T_CollisionOp, T_PredicatePair, T_ParticleGroup, T_ParticleGroup, colliderIndex, pairIndex>
                {
                    void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep)
                    {
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        auto globalIdSource = dc.get<IdAllocator>("nextJobId");

                        DoSameSpeciesCollision<T_CollisionOp, T_PredicatePair, T_ParticleGroup, colliderIndex, pairIndex>{}(
                            memPool,
                            currentStep,
                            globalIdSource->getDeviceCounter());
                    }
                };
            }

            template<
                typename T_CollisionOp,
                typename T_BasePopulation,
                typename T_PeerPopulation,
                typename T_PredicatePair,
                uint32_t colliderIndex,
                uint32_t pairIndex>
            struct PeerPairRunner
            {
                void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep)
                {
                    using BasePopulation = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_BasePopulation>;

                    using PeerPopulation = acclib::particles::meta::LookupByNameOrType_t<AllSpeciesList, T_PeerPopulation>;

                    using PairScatterFunctor =
                        typename boost::mpl::apply2<T_CollisionOp, BasePopulation, PeerPopulation>::type;

                    detail::PeerPairRunner<PairScatterFunctor, T_PredicatePair, BasePopulation, PeerPopulation, colliderIndex, pairIndex>{}(
                        memPool,
                        currentStep);
                }
            };

        }
    }
}
