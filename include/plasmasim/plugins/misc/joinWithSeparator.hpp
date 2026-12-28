
#pragma once

#include <numeric>
#include <string>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<typename T_Container>
            std::string joinWithSeparator(T_Container& container, std::string const& separator = ",")
            {
                return std::accumulate(
                    container.begin(),
                    container.end(),
                    std::string(),
                    [&](std::string const& result, std::string const& nextElement)
                    { return result.empty() ? nextElement : result + separator + nextElement; });
            }
        }
    }
}
