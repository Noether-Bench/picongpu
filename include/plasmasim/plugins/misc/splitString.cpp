
#include "plasmasim/plugins/misc/splitString.hpp"

#include <regex>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            std::vector<std::string> splitString(std::string const& input, std::string const& regex)
            {
                std::regex re(regex);
                std::sregex_token_iterator first{input.begin(), input.end(), re, -1};
                std::sregex_token_iterator last;

                return {first, last};
            }
        }
    }
}
