
#pragma once

#include "acclib/misc/splitString.hpp"
#include "acclib/moduleSystem/Slice.hpp"
#include "acclib/verify.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

namespace acclib
{
    namespace moduleSystem
    {
        namespace detail
        {
            inline bool is_number(std::string const& str)
            {
                return std::all_of(str.begin(), str.end(), ::isdigit);
            }
        }

        inline std::vector<Slice> parseSlice(std::string const& str, auto const applyDefaults)
        {
            std::vector<Slice> result;
            auto const sliceTokens = misc::splitString(str, ",");
            for(auto slice : sliceTokens)
            {
                if(slice.empty())
                    continue;
                else
                {
                    slice += ":";
                }

                auto const sliceFields = misc::splitString(slice, ":");
                ACCLIB_VERIFY_MSG(
                    !sliceFields.empty(),
                    std::string("time slice without a defined element is not allowed") + str);

                uint32_t n = 0;
                bool const singleField = sliceFields.size() == 1u;
                Slice builtSlice;

                for(auto& component : sliceFields)
                {
                    if(n == 3)
                        break;
                    ACCLIB_VERIFY_MSG(
                        component.empty() || detail::is_number(component) || (n == 1 && component == "-1"),
                        std::string("value") + component + " in " + str + "is not a number");

                    builtSlice.setValue(n, component);
                    if(singleField)
                    {
                        builtSlice = applyDefaults(builtSlice);
                    }
                    n++;
                }
                result.push_back(builtSlice);
            }
            return result;
        }

        inline std::vector<Slice> stringToTimeSlices(std::string const& str)
        {
            return parseSlice(
                str,
                [](Slice const& slice)
                {
                    Slice s = slice;
                    s.values[2] = s.values[0];
                    s.values[0] = 0;
                    s.values[1] = static_cast<uint32_t>(-1);
                    return s;
                });
        }

        inline std::vector<Slice> parseRangeSlice(std::string const& str)
        {
            return parseSlice(
                str,
                [](Slice const& slice)
                {
                    Slice s = slice;
                    s.values[1] = s.values[0] + 1;
                    s.values[2] = 1;
                    return s;
                });
        }

    }
}
