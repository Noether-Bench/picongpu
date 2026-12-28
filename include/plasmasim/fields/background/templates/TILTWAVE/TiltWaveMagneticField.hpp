

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/background/templates/TILTWAVE/fieldComponentCount.hpp"

#include <acclib/dimensions/NdVector.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace templates
    {
        namespace twts
        {
            namespace detail
            {
                //! positions of the field components of one cell and the pulse time to evaluate them at
                struct FieldSamples
                {
                    acclib::math::Vector<vecD_64, fieldComponentCount> pos_SI;
                    scalar_64 time;
                };
            }

            class TiltWaveMagneticField
            {
            public:
                using float_pulse = scalar_X;

                enum PulsePolarMode
                {
                    POLARIZED_X = 1u,
                    POLARIZED_YZ = 2u,
                };

                ACCLIB_ALIGN(halfGlobalSize, NdVector<spatialDims>);
                ACCLIB_ALIGN(focal_pos_SI, scalar_64 const);
                ACCLIB_ALIGN(carrier_wavelength_SI, scalar_64 const);
                ACCLIB_ALIGN(pulse_duration_SI, scalar_64 const);
                ACCLIB_ALIGN(waist_x_SI, scalar_64 const);
                ACCLIB_ALIGN(waist_y_SI, scalar_64 const);
                ACCLIB_ALIGN(phi, scalar_X const);
                ACCLIB_ALIGN(phiSign, scalar_X);
                ACCLIB_ALIGN(vel_ratio, scalar_X const);
                ACCLIB_ALIGN(user_delay_SI, scalar_64 const);
                ACCLIB_ALIGN(dt, scalar_64 const);
                ACCLIB_ALIGN(meters_per_code_length, scalar_64 const);
                ACCLIB_ALIGN(initialTimeShift, scalar_64);
                ACCLIB_ALIGN(auto_delay, bool const);
                ACCLIB_ALIGN(pol, PulsePolarMode const);

                HOST_INLINE
                TiltWaveMagneticField(
                    scalar_64 const focal_pos_SI,
                    scalar_64 const carrier_wavelength_SI,
                    scalar_64 const pulse_duration_SI,
                    scalar_64 const waist_x_SI,
                    scalar_64 const waist_y_SI,
                    scalar_X const phi = 90. * (PI / 180.),
                    scalar_X const vel_ratio = 1.0,
                    scalar_64 const user_delay_SI = 0.0,
                    bool const auto_delay = true,
                    PulsePolarMode const pol = POLARIZED_X);


                HOST_DEVICE_INLINE vec3_X operator()(NdVector<spatialDims> const& tileCellCoord, uint32_t const currentStep) const;

                HOST_DEVICE_INLINE float_pulse calcTILTWAVEBy(vec3_64 const& pos, scalar_64 const time) const;

                HOST_DEVICE_INLINE float_pulse calcTILTWAVEBz_polX(vec3_64 const& pos, scalar_64 const time) const;

                HOST_DEVICE_INLINE float_pulse calcTILTWAVEBx(vec3_64 const& pos, scalar_64 const time) const;

                HOST_DEVICE_INLINE float_pulse calcTILTWAVEBz_polYZ(vec3_64 const& pos, scalar_64 const time) const;

                template<unsigned T_spaceDim>
                HOST_DEVICE_INLINE vec3_X getTILTWAVEBfield_Normalized(detail::FieldSamples const& samples) const;

                template<unsigned T_spaceDim>
                HOST_DEVICE_INLINE vec3_X getTILTWAVEBfield_Normalized_Ey(detail::FieldSamples const& samples) const;
            };

        }
    }
}
