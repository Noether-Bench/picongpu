
#pragma once

#include <algorithm>

namespace plasmasim
{
    namespace plugins
    {
        namespace misc
        {
            template<typename T_Container>
            bool hasElement(T_Container const& container, typename T_Container::value_type const& value)
            {
                auto it = std::find(container.begin(), container.end(), value);

                return it != container.end();
            }
        }
    }
}
