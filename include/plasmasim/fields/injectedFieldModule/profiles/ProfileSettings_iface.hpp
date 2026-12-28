
#pragma once

#include "plasmasim/defines.hpp"

namespace plasmasim
{
    using std::vector;

    namespace fields
    {
        namespace injectedFieldModule
        {
            enum class PolarisationKind
            {
                Linear,
                Helical
            };


            enum class Origin
            {
                Zero,
                Center
            };

            template<typename T, typename = void>
            struct GetOnsetTimeOffset
            {
                static constexpr scalar_X value = 0.0;
            };

            template<typename T>
            struct GetOnsetTimeOffset<T, decltype((void) T::ONSET_TIME_OFFSET_SI, void())>
            {
                static constexpr scalar_X value = T::ONSET_TIME_OFFSET_SI;
            };

            namespace profiles
            {
                struct ProfileSettings
                {
                    static constexpr scalar_64 LASER_WAVELENGTH_SI = 0.8e-6;

                    static constexpr scalar_64 PEAK_E_FIELD_SI = 1.0e6;

                    static constexpr scalar_64 ENVELOPE_DURATION_SI = 10.615e-15 / 4.0;

                    static constexpr scalar_X INITIAL_PHASE = 0.0_X;

                    static constexpr scalar_64 HEADING_X = 0.0;
                    static constexpr scalar_64 HEADING_Y = 1.0;
                    static constexpr scalar_64 HEADING_Z = 0.0;

                    static constexpr scalar_64 FOCAL_POINT_X_SI = 8.0e-5;
                    static constexpr scalar_64 FOCAL_POINT_Y_SI = 5.0e-5;
                    static constexpr scalar_64 FOCAL_POINT_Z_SI = 8.0e-5;

                    static constexpr Origin FOCAL_ORIGIN_X = Origin::Zero;
                    static constexpr Origin FOCAL_ORIGIN_Y = Origin::Zero;
                    static constexpr Origin FOCAL_ORIGIN_Z = Origin::Zero;

                    static constexpr scalar_64 ONSET_TIME_OFFSET_SI = 0.0;

                    static constexpr PolarisationKind PolarisationMode = PolarisationKind::Linear;

                    static constexpr scalar_64 POLARISATION_VECTOR_X = 1.0;
                    static constexpr scalar_64 POLARISATION_VECTOR_Y = 0.0;
                    static constexpr scalar_64 POLARISATION_VECTOR_Z = 0.0;


                    static std::string originToText(Origin origin)
                    {
                        return (!(origin == Origin::Zero) ? ("center") : ("zero"));
                    }
                };
            }
        }
    }
}
