

#pragma once

#include "acclib/types.hpp"

#include <boost/program_options.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace acclib::runControl
{
    enum class RestartPhase : uint8_t
    {
        DISABLED,
        TRY,
        FORCE,
        SUCCESS,
        FAILED
    };

    inline void validate(
        boost::any& v,
        std::vector<std::string> const& values,
        acclib::runControl::RestartPhase* target_type,
        int)
    {
        using namespace boost::program_options;
        validators::check_first_occurrence(v);

        std::string const& s = validators::get_single_string(values);

        if(s == "TRY")
        {
            v = acclib::runControl::RestartPhase::TRY;
        }
        else if(s == "FORCE")
        {
            v = acclib::runControl::RestartPhase::FORCE;
        }
        else
        {
            throw validation_error(validation_error::invalid_option_value);
        }
    }
}
