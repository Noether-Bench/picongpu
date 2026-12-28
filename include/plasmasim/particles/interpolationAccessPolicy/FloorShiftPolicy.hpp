
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>
#include <acclib/math/math.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace interpolationAccessPolicy
        {
            struct FloorShiftPolicy
            {
                template<typename T_ParticleCoord, typename T_MemoryView>
                HOST_DEVICE_INLINE T_MemoryView memory(T_ParticleCoord const& pos, T_MemoryView const& mem) const
                {
                    return mem.shift(precisionConvert<int>(cellBase(pos)));
                }

                template<typename T_ParticleCoord>
                HOST_DEVICE_INLINE T_ParticleCoord position(T_ParticleCoord const& pos) const
                {
                    return pos - cellBase(pos);
                }

            private:
                template<typename T_ParticleCoord>
                HOST_DEVICE_INLINE static T_ParticleCoord cellBase(T_ParticleCoord const& pos)
                {
                    return acclib::math::floor(pos);
                }
            };

        }
    }
}
