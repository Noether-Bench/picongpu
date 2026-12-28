
#include "plasmasim/plugins/misc/ComponentLabels.hpp"

#include <array>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            std::vector<std::string> makeComponentLabels(uint32_t const fieldComponentCount)
            {
                if(fieldComponentCount <= 4)
                {
                    std::array<std::string, 4> names = {"x", "y", "z", "w"};
                    return std::vector<std::string>{names.begin(), names.begin() + fieldComponentCount};
                }
                else if(fieldComponentCount == 6)
                    return {"xy", "xz", "yx", "yz", "zx", "zy"};
                else
                {
                    auto result = std::vector<std::string>(fieldComponentCount);
                    for(auto i = 0u; i < result.size(); i++)
                        result[i] = "component" + std::to_string(i);
                    return result;
                }
            }

        }
    }
}
