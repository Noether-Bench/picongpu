
#include "acclib/misc/splitString.hpp"

#include <regex>
#include <string>
#include <vector>

namespace acclib
{
    namespace misc
    {
        std::vector<std::string> splitString(std::string const& input, std::string const& delimiter)
        {
            std::regex re(delimiter);
            std::sregex_token_iterator first{input.begin(), input.end(), re, -1};
            std::sregex_token_iterator last;

            return {first, last};
        }
    }
}
