
#pragma once

#include <string>
#include <vector>

namespace acclib
{
    namespace misc
    {
        std::vector<std::string> splitString(std::string const& input, std::string const& delimiter = ",");
    }
}
