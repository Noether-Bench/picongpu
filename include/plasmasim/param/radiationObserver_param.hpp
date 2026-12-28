

#pragma once

#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace radiation_detector
            {
                HOST_DEVICE_INLINE vector_double detectorDirection(int const detector_id_extern)
                {
                    using float_detector = plasmasim::scalar_X;

                    constexpr int N_angle_bins = 16;
                    int const my_index_polar = detector_id_extern / N_angle_bins;
                    int const my_index_azimuth = detector_id_extern % N_angle_bins;


                    plasmasim::scalar_64 const angle_polar_start = -plasmasim::PI / 8.0;
                    plasmasim::scalar_64 const angle_polar_end = +plasmasim::PI / 8.0;
                    constexpr plasmasim::scalar_64 angle_azimuth_start = -plasmasim::PI / 8.0;
                    constexpr plasmasim::scalar_64 angle_azimuth_end = +plasmasim::PI / 8.0;


                    constexpr int N_polar = parameters::num_observers / N_angle_bins;
                    plasmasim::scalar_64 const delta_angle_polar
                        = (angle_polar_end - angle_polar_start) / (N_polar - 1.0);
                    plasmasim::scalar_64 const delta_angle_azimuth
                        = (angle_azimuth_end - angle_azimuth_start) / (N_angle_bins - 1.0);

                    plasmasim::scalar_64 const theta(my_index_polar * delta_angle_polar + angle_polar_start);
                    plasmasim::scalar_64 const phi(my_index_azimuth * delta_angle_azimuth - angle_azimuth_start);

                    float_detector sinDouble;
                    float_detector cosDouble;
                    float_detector sinPolar;
                    float_detector cosPolar;
                    acclib::math::sincos(precisionConvert<float_detector>(phi), sinDouble, cosDouble);
                    acclib::math::sincos(precisionConvert<float_detector>(theta), sinPolar, cosPolar);
                    return vector_double(sinPolar * cosDouble, cosPolar, sinPolar * sinDouble);
                }

            }
        }
    }
}
