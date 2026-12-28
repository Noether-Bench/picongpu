
#pragma once

#include "plasmasim/param/collision_param.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace binaryScatter
        {
            namespace precision
            {
                constexpr float_CLSN operator""_COLL(long double x)
                {
                    return float_CLSN(x);
                }

                using vec3_CLSN = acclib::math::Vector<float_CLSN, 3>;
                float_CLSN const DELTA_T_CLSN = static_cast<float_CLSN>(sim.scaledUnits.getStepSize());
                float_CLSN const PERMITTIVITY_CLSN = static_cast<float_CLSN>(sim.scaledUnits.getPermittivity());
                float_CLSN const WEIGHT_NORM_CLSN
                    = static_cast<float_CLSN>(sim.unit.nominalNumParticlesPerMacroParticle());
                float_CLSN const CELL_VOLUME_CLSN
                    = static_cast<float_CLSN>(sim.scaledUnits.getCellExtent().componentProduct());
            }
        }
    }
}
