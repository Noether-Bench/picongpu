
#pragma once

#include <cstdint>
#include <string>

namespace acclib
{
    namespace type
    {
        enum NeighborSide
        {
            POS_X = 1u,
            NEG_X = 2u,
            Y_GROUP_START = 3u,
            TOP = 6u,
            Z_GROUP_START = 9u,
            X_GROUP_START = 18u
        };

        struct NeighborSideNames
        {
            std::string operator[](uint32_t const exchange) const
            {
                if(exchange >= 27)
                    return std::string("unknown exchange type: ") + std::to_string(exchange);

                char const* names[27]
                    = {"none",
                       "right",
                       "left",
                       "bottom",
                       "right-bottom",
                       "left-bottom",
                       "top",
                       "right-top",
                       "left-top",
                       "back",
                       "right-back",
                       "left-back",
                       "bottom-back",
                       "right-bottom-back",
                       "left-bottom-back",
                       "top-back",
                       "right-top-back",
                       "left-top-back",
                       "front",
                       "right-front",
                       "left-front",
                       "bottom-front",
                       "right-bottom-front",
                       "left-bottom-front",
                       "top-front",
                       "right-top-front",
                       "left-top-front"};
                return names[exchange];
            }
        };

    }

    using namespace type;
}
