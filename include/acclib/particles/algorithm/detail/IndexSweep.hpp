
#pragma once

#include "acclib/workerTeam/Variable.hpp"
#include "acclib/particles/memory/dataRecords/PagePointer.hpp"
#include "acclib/particles/memory/dataRecords/KinematicSnapshot.hpp"

#include <utility>

namespace acclib::particles::algorithm::acc
{
    namespace detail
    {
        struct ApplyPtclFunctor;

        struct ApplyPageFunctor;

        template<typename T_PageFunctor>
        struct PageFunctorInterface
        {
            T_PageFunctor m_invokable;

            DEVICE_INLINE PageFunctorInterface(T_PageFunctor&& functor) : m_invokable(std::forward<T_PageFunctor>(functor))
            {
            }

            template<typename T_Executor, typename T_PageType, typename T_Config>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                workerTeam::Variable<PagePointer<T_PageType>, T_Config>& pageIterLane)
            {
                m_invokable(worker, pageIterLane);
            }

            template<typename T_Executor, typename T_PageType, typename T_Config>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                workerTeam::Variable<PagePointer<T_PageType>, T_Config>& pageIterLane) const
            {
                m_invokable(worker, pageIterLane);
            }

        };

        template<typename T_PageFunctor>
        DEVICE_INLINE auto makePageFunctorInterface(T_PageFunctor&& pageFunctor)
        {
            return PageFunctorInterface<T_PageFunctor>{std::forward<T_PageFunctor>(pageFunctor)};
        }

        template<typename T_ParticleVisitor>
        struct PtclFunctorInterface
        {
            T_ParticleVisitor m_invokable;

            DEVICE_INLINE PtclFunctorInterface(T_ParticleVisitor&& functor)
                : m_invokable(std::forward<T_ParticleVisitor>(functor))
            {
            }

            template<typename T_Executor, typename T_PageType, typename T_AttributeTypeList>
            DEVICE_INLINE void operator()(T_Executor const& worker, KinematicSnapshot<T_PageType, T_AttributeTypeList>& particle)
            {
                m_invokable(worker, particle);
            }

            template<typename T_Executor, typename T_PageType, typename T_AttributeTypeList>
            DEVICE_INLINE void operator()(T_Executor const& worker, KinematicSnapshot<T_PageType, T_AttributeTypeList>& particle) const
            {
                m_invokable(worker, particle);
            }

        };

        template<typename T_ParticleVisitor>
        DEVICE_INLINE auto makePtclFunctorInterface(T_ParticleVisitor&& particleVisitor)
        {
            return PtclFunctorInterface<T_ParticleVisitor>{std::forward<T_ParticleVisitor>(particleVisitor)};
        }

    }
}
