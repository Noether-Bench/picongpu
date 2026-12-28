
#pragma once


#include <acclib/math/Vector.hpp>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_grading_order_for_pml_kappa_and_sigma___change_pml_param,
                    (SIGMA_KAPPA_EXPONENT >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_value_pml_sigma_max_x___change_pml_param,
                    (SIGMA_PEAK_SI[0] >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_value_pml_sigma_max_y___change_pml_param,
                    (SIGMA_PEAK_SI[1] >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_value_pml_sigma_max_z___change_pml_param,
                    (SIGMA_PEAK_SI[2] >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_pml_kappa_max_x_value_less_than_one___change_pml_param,
                    (KAPPA_PEAK[0] >= 1.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_pml_kappa_max_y_value_less_than_one___change_pml_param,
                    (KAPPA_PEAK[1] >= 1.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_pml_kappa_max_z_value_less_than_one___change_pml_param,
                    (KAPPA_PEAK[2] >= 1.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_grading_order_for_pml_alpha___change_pml_param,
                    (ALPHA_EXPONENT >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_pml_alpha_max_x___change_pml_param,
                    (ALPHA_PEAK_SI[0] >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_pml_alpha_max_y___change_pml_param,
                    (ALPHA_PEAK_SI[1] >= 0.0));
                ACCLIB_CASSERT_MSG(
                    You_can_not_set_negative_pml_alpha_max_z___change_pml_param,
                    (ALPHA_PEAK_SI[2] >= 0.0));

                constexpr scalar_64 SCALED_SIGMA_MAX_SI[3]
                    = {SIGMA_PEAK_SI[0] / sim.si.getPermittivity(),
                       SIGMA_PEAK_SI[1] / sim.si.getPermittivity(),
                       SIGMA_PEAK_SI[2] / sim.si.getPermittivity()};

                constexpr scalar_64 SCALED_SIGMA_MAX[3]
                    = {SCALED_SIGMA_MAX_SI[0] * sim.unit.time(),
                       SCALED_SIGMA_MAX_SI[1] * sim.unit.time(),
                       SCALED_SIGMA_MAX_SI[2] * sim.unit.time()};

                constexpr scalar_64 SCALED_ALPHA_MAX_SI[3]
                    = {ALPHA_PEAK_SI[0] / sim.si.getPermittivity(),
                       ALPHA_PEAK_SI[1] / sim.si.getPermittivity(),
                       ALPHA_PEAK_SI[2] / sim.si.getPermittivity()};

                constexpr scalar_64 SCALED_ALPHA_MAX[3]
                    = {SCALED_ALPHA_MAX_SI[0] * sim.unit.time(),
                       SCALED_ALPHA_MAX_SI[1] * sim.unit.time(),
                       SCALED_ALPHA_MAX_SI[2] * sim.unit.time()};

            }
        }
    }
}
