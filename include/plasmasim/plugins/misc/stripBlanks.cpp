
#include "plasmasim/plugins/misc/stripBlanks.hpp"

#include <algorithm>
#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            std::string stripBlanks(std::string value)
            {
                value.erase(std::remove(value.begin(), value.end(), ' '), value.end());

                return value;
            }
        }
    }
}
