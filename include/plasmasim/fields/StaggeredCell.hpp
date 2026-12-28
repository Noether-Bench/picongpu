
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/traits/FieldStagger.hpp"

#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace fields
    {
        struct StaggeredCell
        {
        };

    }

    namespace traits
    {
        template<uint32_t T_spaceDims>
        struct FieldStagger<fields::StaggeredCell, CurrentField, T_spaceDims>
            : public FieldStagger<fields::StaggeredCell, ElectricField, T_spaceDims>
        {
            HOST_DEVICE_INLINE FieldStagger() = default;
        };

        template<uint32_t T_spaceDims>
        struct FieldStagger<fields::StaggeredCell, FieldScratch, T_spaceDims>
        {
            using StaggerVec = acclib::math::Vector<scalar_X, T_spaceDims>;
            using ReturnType = acclib::math::Vector<StaggerVec, AXES1>;

            HOST_DEVICE_INLINE FieldStagger() = default;

            HOST_DEVICE_INLINE ReturnType operator()() const
            {
                return ReturnType(StaggerVec::create(0.0));
            }
        };

        template<>
        struct FieldStagger<fields::StaggeredCell, MagneticField, AXES2>
        {
            using StaggerTriple2D = ::acclib::math::Vector<vec2_X, AXES3> const;

            HOST_DEVICE_INLINE FieldStagger() = default;

            HOST_DEVICE_INLINE StaggerTriple2D operator()() const
            {
                vec2_X const bOffset_x(0.0, 0.5);
                vec2_X const bOffset_y(0.5, 0.0);
                vec2_X const bOffset_z(0.5, 0.5);

                return StaggerTriple2D(bOffset_x, bOffset_y, bOffset_z);
            }
        };

        template<>
        struct FieldStagger<fields::StaggeredCell, MagneticField, AXES3>
        {
            using StaggerTriple3D = ::acclib::math::Vector<vec3_X, AXES3> const;

            HOST_DEVICE_INLINE FieldStagger() = default;

            HOST_DEVICE_INLINE StaggerTriple3D operator()() const
            {
                vec3_X const bOffset_x(0.0, 0.5, 0.5);
                vec3_X const bOffset_y(0.5, 0.0, 0.5);
                vec3_X const bOffset_z(0.5, 0.5, 0.0);

                return StaggerTriple3D(bOffset_x, bOffset_y, bOffset_z);
            }
        };

        template<>
        struct FieldStagger<fields::StaggeredCell, ElectricField, AXES2>
        {
            using StaggerTriple2D = ::acclib::math::Vector<vec2_X, AXES3> const;

            HOST_DEVICE_INLINE FieldStagger() = default;

            HOST_DEVICE_INLINE StaggerTriple2D operator()() const
            {
                vec2_X const eOffset_x(0.5, 0.0);
                vec2_X const eOffset_y(0.0, 0.5);
                vec2_X const eOffset_z(0.0, 0.0);

                return StaggerTriple2D(eOffset_x, eOffset_y, eOffset_z);
            }
        };

        template<>
        struct FieldStagger<fields::StaggeredCell, ElectricField, AXES3>
        {
            using StaggerTriple3D = ::acclib::math::Vector<vec3_X, AXES3> const;

            HOST_DEVICE_INLINE FieldStagger() = default;

            HOST_DEVICE_INLINE StaggerTriple3D operator()() const
            {
                vec3_X const eOffset_x(0.5, 0.0, 0.0);
                vec3_X const eOffset_y(0.0, 0.5, 0.0);
                vec3_X const eOffset_z(0.0, 0.0, 0.5);

                return StaggerTriple3D(eOffset_x, eOffset_y, eOffset_z);
            }
        };

    }
}
