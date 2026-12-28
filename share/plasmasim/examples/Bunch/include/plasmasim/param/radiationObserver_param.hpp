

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

                    int const observer_index = detector_id_extern;

                    constexpr plasmasim::scalar_64 gamma_theta_product = 1.5;
                    constexpr plasmasim::scalar_64 gamma = 5.0;
                    constexpr plasmasim::scalar_64 polarMax = gamma_theta_product / gamma;

                    constexpr plasmasim::scalar_64 angle_step = 2.0 * polarMax / (parameters::num_observers);

                    plasmasim::scalar_64 const theta(observer_index * angle_step - polarMax + plasmasim::PI);

                    float_detector sinPolar;
                    float_detector cosPolar;
                    acclib::math::sincos(precisionConvert<float_detector>(theta), sinPolar, cosPolar);
                    return vector_double(sinPolar, cosPolar, 0.0);
                }

            }
        }
    }
}
