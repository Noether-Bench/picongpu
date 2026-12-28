
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/CollisionOperator_iface.hpp"
#include "plasmasim/particles/binaryScatter/PeerPairRunner.hpp"

#include <acclib/meta/IndexSweep.hpp>
#include <acclib/meta/TypeAccessors.hpp>
#include <acclib/meta/conversion/GuardedApply.hpp>
#include <acclib/meta/conversion/WrapInList.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace detail
            {
                template<typename T_ColliderPairSeq, typename T_CollisionOperator, uint32_t colliderIndex>
                struct InvokeColliderPairwise
                {
                    template<size_t... I>
                    HOST_INLINE void operator()(
                        std::index_sequence<I...>,
                        std::shared_ptr<DeviceMemoryPool> const& memPool,
                        uint32_t currentStep)
                    {
                        (binaryScatter::PeerPairRunner<
                             typename T_CollisionOperator::Functor,
                             typename acclib::mp_at_c<T_ColliderPairSeq, I>::first,
                             typename acclib::mp_at_c<T_ColliderPairSeq, I>::second,
                             typename T_CollisionOperator::PredicatePair,
                             colliderIndex,
                             I>{}(memPool, currentStep),
                         ...);
                    }
                };
            }

            template<typename T_CollisionOperator, uint32_t colliderIndex>
            struct InvokeCollider
            {
                void operator()(std::shared_ptr<DeviceMemoryPool> const& memPool, uint32_t currentStep)
                {
                    using ColliderPairSeq = acclib::WrapInList<typename T_CollisionOperator::ParticlePairSet>;
                    constexpr size_t pairCount = acclib::mp_size<ColliderPairSeq>::value;
                    std::make_index_sequence<pairCount> index{};
                    detail::InvokeColliderPairwise<ColliderPairSeq, T_CollisionOperator, colliderIndex>{}(
                        index,
                        memPool,
                        currentStep);
                }
            };
        }
    }
}
