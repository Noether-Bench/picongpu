
#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>

namespace plasmasim
{
    struct PhaseAxis
    {
        uint32_t momentum;
        uint32_t space;

        enum momentum_component
        {
            px = 0u,
            py = 1u,
            pz = 2u
        };

        enum spatial_coordinate
        {
            x = 0u,
            y = 1u,
            z = 2u
        };

        std::string momentumLabel() const
        {
            static char const* const momentumLabels[] = {"px", "py", "pz"};
            if(momentum > pz)
                throw std::runtime_error("Unreachable!");
            return momentumLabels[momentum];
        }

        std::string spatialLabel() const
        {
            static char const* const spatialLabels[] = {"x", "y", "z"};
            if(space > z)
                throw std::runtime_error("Unreachable!");
            return spatialLabels[space];
        }
    };

}
