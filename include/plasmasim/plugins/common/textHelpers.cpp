
#include "plasmasim/plugins/common/textHelpers.hpp"

#include <array>

namespace plasmasim
{
    namespace helper
    {
        std::string getDateString(std::string format)
        {
            time_t rawtime;
            struct tm* brokenDownTime;
            std::array<char, 30> buffer{};

            time(&rawtime);
            brokenDownTime = localtime(&rawtime);

            strftime(buffer.data(), buffer.size(), format.c_str(), brokenDownTime);

            std::stringstream dateStream;
            dateStream << buffer.data();

            return dateStream.str();
        }
    }
}
