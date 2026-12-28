
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace plasmasim
{
    class GridDistributionParser
    {
    private:
        struct ExtentCountPair
        {
            uint32_t extent;
            uint32_t count;
        };

        using value_type = std::vector<ExtentCountPair>;

    public:
        GridDistributionParser(std::string const s);

        uint32_t getOffset(uint32_t const gpuPosition, uint32_t const totalCellCount) const;

        uint32_t cellsOnDevice(uint32_t const gpuPosition) const;

        void checkDeviceCount(uint32_t const numDevices) const;

    private:
        value_type parsedSegments;

        value_type parse(std::string const s) const;
    };

}
