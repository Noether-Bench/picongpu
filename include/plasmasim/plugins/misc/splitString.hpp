
#pragma once

#include <string>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            std::vector<std::string> splitString(std::string const& input, std::string const& regex = ",");
        }
    }
}
