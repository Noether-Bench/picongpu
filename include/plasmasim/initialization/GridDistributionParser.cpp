
#include "plasmasim/initialization/GridDistributionParser.hpp"

#include <acclib/verify.hpp>

#include <cstdint>
#include <iterator>
#include <numeric>
#include <regex>
#include <string>
#include <vector>

namespace plasmasim
{
    GridDistributionParser::GridDistributionParser(std::string const s)
    {
        parsedSegments = parse(s);
    }

    uint32_t GridDistributionParser::getOffset(uint32_t const gpuPosition, uint32_t const totalCellCount) const
    {
        auto iter = parsedSegments.begin();
        uint32_t i = iter->count - 1u;
        uint32_t sum = 0u;

        while(i < gpuPosition)
        {
            sum += iter->extent * iter->count;

            ++iter;
            i += iter->count;
        }

        sum += iter->extent * (gpuPosition + iter->count - i - 1u);

        uint32_t const summedCells = std::accumulate(
            parsedSegments.begin(),
            parsedSegments.end(),
            0u,
            [](uint32_t cells, ExtentCountPair const& segment) { return cells + segment.extent * segment.count; });

        ACCLIB_VERIFY(summedCells == totalCellCount);

        return sum;
    }

    uint32_t GridDistributionParser::cellsOnDevice(uint32_t const gpuPosition) const
    {
        auto iter = parsedSegments.begin();
        uint32_t i = iter->count - 1u;

        while(i < gpuPosition)
        {
            ++iter;
            i += iter->count;
        }

        return iter->extent;
    }

    void GridDistributionParser::checkDeviceCount(uint32_t const numDevices) const
    {
        uint32_t const subdomainTotal = std::accumulate(
            parsedSegments.begin(),
            parsedSegments.end(),
            0u,
            [](uint32_t devices, ExtentCountPair const& segment) { return devices + segment.count; });

        ACCLIB_VERIFY(subdomainTotal == numDevices);
    }

    GridDistributionParser::value_type GridDistributionParser::parse(std::string const s) const
    {
        std::regex tokenPattern(R"([0-9]+(\{[0-9]+})*)", std::regex::egrep);

        std::sregex_token_iterator iter(s.begin(), s.end(), tokenPattern, 0);
        std::sregex_token_iterator end;

        value_type subdomainList;
        subdomainList.reserve(std::distance(iter, end));

        for(; iter != end; ++iter)
        {
            std::string pM = *iter;

            std::regex countPattern(R"((.*\{)|(}))", std::regex::egrep);
            std::string count = std::regex_replace(pM, countPattern, "");

            std::regex extentPattern(R"(\{.*})", std::regex::egrep);
            std::string extent = std::regex_replace(pM, extentPattern, "");

            if(count == *iter)
                count = "1";

            ExtentCountPair const g
                = {static_cast<uint32_t>(std::stoul(extent)), static_cast<uint32_t>(std::stoul(count))};
            subdomainList.emplace_back(g);
        }

        return subdomainList;
    }

}
