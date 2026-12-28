

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>
#include <acclib/memory/Align.hpp>

namespace plasmasim
{
    template<typename T_GatherFunctor, typename T_MemoryView, typename T_FieldStagger>
    struct GatherForPusher
    {
        using GatherFunctor = T_GatherFunctor;

        HOST_DEVICE_INLINE
        GatherForPusher(T_FieldStagger const& staggerPos, T_MemoryView const& mem)
            : m_mem(mem)
            , m_fieldStagger(staggerPos)
        {
        }

        template<typename T_ParticleCoord>
        HOST_DEVICE_INLINE vec3_X operator()(T_ParticleCoord const& pos) const
        {
            return sampleAt(m_mem, pos);
        }

        template<typename T_ParticleCoord, typename T_MemoryPolicy>
        HOST_DEVICE_INLINE vec3_X operator()(T_ParticleCoord const& pos, T_MemoryPolicy const& memoryPolicy) const
        {
            return sampleAt(memoryPolicy.memory(pos, m_mem), memoryPolicy.position(pos));
        }


    private:
        template<typename T_View, typename T_ParticleCoord>
        HOST_DEVICE_INLINE vec3_X sampleAt(T_View const& view, T_ParticleCoord const& pos) const
        {
            return GatherFunctor()(view, pos, m_fieldStagger);
        }

        ACCLIB_ALIGN(m_mem, T_MemoryView);
        ACCLIB_ALIGN(m_fieldStagger, T_FieldStagger const);
    };

    template<typename T_GatherFunctor>
    struct CreateGatherForPusher
    {
        template<typename T_FieldStagger, typename T_MemoryView>
        HOST_DEVICE_INLINE GatherForPusher<T_GatherFunctor, T_MemoryView, T_FieldStagger> operator()(
            T_FieldStagger const& staggerPos,
            T_MemoryView const& mem)
        {
            return GatherForPusher<T_GatherFunctor, T_MemoryView, T_FieldStagger>(staggerPos, mem);
        }
    };

}
