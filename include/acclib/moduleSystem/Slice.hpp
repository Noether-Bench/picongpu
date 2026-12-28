
#pragma once

#include "acclib/verify.hpp"

#include <array>
#include <charconv>
#include <cstdint>
#include <string>

namespace acclib
{
    namespace moduleSystem
    {
        struct Slice
        {
            std::array<uint32_t, 3> values;

            std::string toString() const
            {
                std::string result;
                result = std::to_string(values[0]) + ":" + std::to_string(values[1]) + ":" + std::to_string(values[2]);
                return result;
            }

            void setValue(uint32_t const idx, std::string const& str)
            {
                if(!str.empty())
                {
                    auto value = static_cast<uint32_t>(std::stoul(str));
                    ACCLIB_VERIFY_MSG(!(idx == 2 && value == 0), "Zero is not a valid period");
                    values.at(idx) = value;
                }
            }

            Slice(uint32_t start = 0, uint32_t end = uint32_t(-1), uint32_t period = 1)
                :
                values({start, end, period})
            {
            }
        };
    }
}
