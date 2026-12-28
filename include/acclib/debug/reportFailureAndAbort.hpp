
#pragma once

#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace acclib
{
    namespace
    {
        inline void reportFailureAndAbort(
            std::string const exp,
            std::string const filename,
            uint32_t const sourceLine,
            std::string const msg = std::string())
        {
            std::stringstream line;
            line << sourceLine;

            throw std::runtime_error(
                "expression (" + exp + ") failed in file (" + filename + ":" + line.str() + ") : " + msg);
        }
    }
}
