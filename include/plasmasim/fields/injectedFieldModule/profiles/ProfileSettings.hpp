
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/ProfileSettings_iface.hpp"

#include <acclib/algorithms/math/Constants.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                namespace detail
                {
                    template<typename T_ProfileSettings>
                    struct ScaledProfileSettings : public T_ProfileSettings
                    {
                        using Params = T_ProfileSettings;

                        static constexpr scalar_X LASER_WAVELENGTH
                            = static_cast<scalar_X>(Params::LASER_WAVELENGTH_SI / sim.unit.length());

                        static constexpr scalar_X f = static_cast<scalar_X>(sim.scaledUnits.getLightVelocity() / LASER_WAVELENGTH);

                        static constexpr scalar_X CARRIER_ANG_FREQ = acclib::math::Pi<scalar_X>::doubleValue * f;

                        static constexpr scalar_X PEAK_E_FIELD
                            = static_cast<scalar_X>(Params::PEAK_E_FIELD_SI / sim.unit.eFieldScale());

                        static constexpr scalar_X ENVELOPE_DURATION
                            = static_cast<scalar_X>(Params::ENVELOPE_DURATION_SI / sim.unit.time());


                    private:
                        HOST_DEVICE_INLINE static constexpr scalar_64 getHeadingZ()
                        {
                            if constexpr(spatialDims == 3)
                                return Params::HEADING_Z;
                            return 0.0;
                        }

                        HOST_INLINE static constexpr scalar_64 getFocalPointZ()
                        {
                            if constexpr(spatialDims == 3)
                                return Params::FOCAL_POINT_Z_SI;
                            return 0.0;
                        }

                    public:
                        static constexpr scalar_X ONSET_TIME_OFFSET
                            = static_cast<scalar_X>(GetOnsetTimeOffset<Params>::value / sim.unit.time());
                        ACCLIB_CASSERT_MSG(
                            _error_laser_onset_time_offset_must_be_positive____check_your_injectedField_param_file,
                            (ONSET_TIME_OFFSET >= 0.0));

                        static constexpr scalar_X HEADING_CODE_X = static_cast<scalar_X>(Params::HEADING_X);
                        static constexpr scalar_X HEADING_CODE_Y = static_cast<scalar_X>(Params::HEADING_Y);
                        static constexpr scalar_X HEADING_CODE_Z = static_cast<scalar_X>(getHeadingZ());

                        static constexpr scalar_64 headingNormSq = HEADING_CODE_X * HEADING_CODE_X + HEADING_CODE_Y * HEADING_CODE_Y + HEADING_CODE_Z * HEADING_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_direction_vector_must_be_unit____check_your_injectedField_param_file,
                            (headingNormSq > 0.9999) && (headingNormSq < 1.0001));

                        static constexpr scalar_X POLARISATION_CODE_X = static_cast<scalar_X>(Params::POLARISATION_VECTOR_X);
                        static constexpr scalar_X POLARISATION_CODE_Y = static_cast<scalar_X>(Params::POLARISATION_VECTOR_Y);
                        static constexpr scalar_X POLARISATION_CODE_Z = static_cast<scalar_X>(Params::POLARISATION_VECTOR_Z);

                        static constexpr scalar_64 polarisationNormSq
                            = POLARISATION_CODE_X * POLARISATION_CODE_X + POLARISATION_CODE_Y * POLARISATION_CODE_Y + POLARISATION_CODE_Z * POLARISATION_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_polarization_direction_vector_must_be_unit____check_your_injectedField_param_file,
                            (polarisationNormSq > 0.9999) && (polarisationNormSq < 1.0001));

                        static constexpr scalar_64 orthogonalityDot
                            = HEADING_CODE_X * POLARISATION_CODE_X + HEADING_CODE_Y * POLARISATION_CODE_Y + HEADING_CODE_Z * POLARISATION_CODE_Z;
                        ACCLIB_CASSERT_MSG(
                            _error_laser_polarization_direction_vector_must_be_orthogonal_to_heading_direction____check_your_injectedField_param_file,
                            (orthogonalityDot > -0.0001) && (orthogonalityDot < 0.0001));

                        static constexpr scalar_X FOCAL_POINT_X
                            = static_cast<scalar_X>(Params::FOCAL_POINT_X_SI / sim.unit.length());
                        static constexpr scalar_X FOCAL_POINT_Y
                            = static_cast<scalar_X>(Params::FOCAL_POINT_Y_SI / sim.unit.length());
                        static constexpr scalar_X FOCAL_POINT_Z
                            = static_cast<scalar_X>(getFocalPointZ() / sim.unit.length());
                    };

                    template<typename T_ProfileSettings>
                    struct ScaledTransversalGaussianSettings : public ScaledProfileSettings<T_ProfileSettings>
                    {
                        using Params = T_ProfileSettings;

                        static constexpr scalar_X WAIST_AXIS_1
                            = static_cast<scalar_X>(Params::WAIST_AXIS_1_SI / sim.unit.length());
                        static constexpr scalar_X WAIST_AXIS_2
                            = static_cast<scalar_X>(Params::WAIST_AXIS_2_SI / sim.unit.length());
                    };

                }
            }
        }
    }
}
