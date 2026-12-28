
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/param/speciesAttributes_param.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"
#include "plasmasim/traits/Unit.hpp"
#include "plasmasim/traits/UnitDimension.hpp"

#include <string>
#include <vector>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_TagKey>
        struct FileRecordName
        {
            std::string operator()() const
            {
                return T_TagKey::getName();
            }
        };

        template<>
        struct FileRecordName<gridPositionCells>
        {
            std::string operator()() const
            {
                return std::string("positionOffset");
            }
        };

        template<>
        struct FileRecordName<particleSerial>
        {
            std::string operator()() const
            {
                return std::string("id");
            }
        };

        template<typename T_TagKey>
        struct FileRecordUnit
        {
            std::vector<double> operator()() const
            {
                return Unit<T_TagKey>::get();
            }
        };

        template<>
        struct FileRecordUnit<gridPositionCells>
        {
            std::vector<double> operator()() const
            {
                std::vector<double> unit(spatialDims);
                for(uint32_t i = 0; i < spatialDims; ++i)
                    unit[i] = sim.scaledUnits.getCellExtent()[i] * sim.unit.length();

                return unit;
            }
        };

        template<typename T_TagKey>
        struct FileRecordUnitDimension
        {
            std::vector<scalar_64> operator()() const
            {
                return UnitDimension<T_TagKey>::get();
            }
        };

        template<>
        struct FileRecordUnitDimension<gridPositionCells>
        {
            std::vector<scalar_64> operator()() const
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                unitDimension.at(BaseUnitIndex::length) = 1.0;

                return unitDimension;
            }
        };

    }
}
