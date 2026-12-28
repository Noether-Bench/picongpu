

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

                    constexpr plasmasim::scalar_64 angular_span = plasmasim::PI / 2.0;

                    constexpr plasmasim::scalar_64 angular_step = 1.0 * angular_span / (N_angle_bins - 1);

                    plasmasim::scalar_64 const theta(my_index_polar * angular_step + 0.5 * plasmasim::PI);
                    plasmasim::scalar_64 const phi(my_index_azimuth * angular_step);

                    float_detector sinDouble;
                    float_detector cosDouble;
                    float_detector sinPolar;
                    float_detector cosPolar;
                    acclib::math::sincos(precisionConvert<float_detector>(phi), sinDouble, cosDouble);
                    acclib::math::sincos(precisionConvert<float_detector>(theta), sinPolar, cosPolar);
                    return vector_double(sinPolar * cosDouble, sinPolar * sinDouble, cosPolar);
                }

            }
        }
    }
}
