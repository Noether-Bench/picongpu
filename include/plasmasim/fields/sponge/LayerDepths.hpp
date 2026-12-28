
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/traits/GetPropertyTree.hpp>

#include <cstdint>
#include <memory>
#include <string>

namespace plasmasim::fields::sponge
{
    class LayerDepths
    {
    public:
        LayerDepths()
        {
            for(uint32_t axis = 0u; axis < 3u; axis++)
                for(uint32_t direction = 0u; direction < 2u; direction++)
                    (*this)(axis, direction) = 0u;
        }

        uint32_t operator()(uint32_t const axis, uint32_t const direction) const
        {
            return layerThickness[axis][direction];
        }

        uint32_t& operator()(uint32_t const axis, uint32_t const direction)
        {
            return layerThickness[axis][direction];
        }

        acclib::NdVector<spatialDims> getLowBorder() const
        {
            acclib::NdVector<spatialDims> result;
            for(uint32_t axis = 0u; axis < spatialDims; axis++)
                result[axis] = (*this)(axis, 0);
            return result;
        }

        acclib::NdVector<spatialDims> getHighBorder() const
        {
            acclib::NdVector<spatialDims> result;
            for(uint32_t axis = 0u; axis < spatialDims; axis++)
                result[axis] = (*this)(axis, 1);
            return result;
        }

    private:
        uint32_t layerThickness[3][2];
    };
}
