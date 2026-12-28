
#pragma once

#include "plasmasim/particles/traits/MacroWeightFlag.hpp"
#include "plasmasim/particles/traits/WeightExponent.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"
#include "plasmasim/traits/Unit.hpp"
#include "plasmasim/traits/UnitDimension.hpp"

#include <vector>

namespace plasmasim
{
    namespace traits
    {
        template<typename T_Item>
        struct Unit<position<T_Item>>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(spatialDims);
                for(uint32_t i = 0; i < spatialDims; ++i)
                    unit[i] = sim.scaledUnits.getCellExtent()[i] * sim.unit.length();

                return unit;
            }
        };

        template<typename T_Item>
        struct UnitDimension<position<T_Item>>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                unitDimension.at(BaseUnitIndex::length) = 1.0;

                return unitDimension;
            }
        };

        template<typename T_Item>
        struct MacroWeightFlag<position<T_Item>>
        {
            static bool get()
            {
                return false;
            }
        };

        template<typename T_Item>
        struct WeightExponent<position<T_Item>>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<emissionMask>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<emissionMask>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<emissionMask>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<emissionMask>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<transitionEmissionMask>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<transitionEmissionMask>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<transitionEmissionMask>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<transitionEmissionMask>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<momentum>
        {
            static std::vector<double> get()
            {
                uint32_t const components = ComponentCountTrait<typename momentum::type>::value;

                std::vector<double> unit(components);
                for(uint32_t i = 0; i < components; ++i)
                    unit[i] = sim.unit.mass() * sim.unit.speed();

                return unit;
            }
        };

        template<>
        struct UnitDimension<momentum>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                unitDimension.at(BaseUnitIndex::length) = 1.0;
                unitDimension.at(BaseUnitIndex::mass) = 1.0;
                unitDimension.at(BaseUnitIndex::time) = -1.0;

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<momentum>
        {
            static bool get()
            {
                return true;
            }
        };

        template<>
        struct WeightExponent<momentum>
        {
            static scalar_64 get()
            {
                return 1.0;
            }
        };

        template<>
        struct Unit<momentumPrevious>
        {
            static std::vector<double> get()
            {
                uint32_t const components = ComponentCountTrait<typename momentumPrevious::type>::value;

                std::vector<double> unit(components);
                for(uint32_t i = 0; i < components; ++i)
                    unit[i] = sim.unit.mass() * sim.unit.speed();

                return unit;
            }
        };

        template<>
        struct UnitDimension<momentumPrevious>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                unitDimension.at(BaseUnitIndex::length) = 1.0;
                unitDimension.at(BaseUnitIndex::mass) = 1.0;
                unitDimension.at(BaseUnitIndex::time) = -1.0;

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<momentumPrevious>
        {
            static bool get()
            {
                return true;
            }
        };

        template<>
        struct WeightExponent<momentumPrevious>
        {
            static scalar_64 get()
            {
                return 1.0;
            }
        };

        template<>
        struct Unit<weighting>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<weighting>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<weighting>
        {
            static bool get()
            {
                return true;
            }
        };

        template<>
        struct WeightExponent<weighting>
        {
            static scalar_64 get()
            {
                return 1.0;
            }
        };

        template<>
        struct Unit<weightDampingScale>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<weightDampingScale>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<weightDampingScale>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<weightDampingScale>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<fieldSampleE>
        {
            static std::vector<double> get()
            {
                uint32_t const components = 3u;

                std::vector<double> const unit(components, sim.unit.eFieldScale());

                return unit;
            }
        };

        template<>
        struct UnitDimension<fieldSampleE>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(7, 0.0);
                unitDimension.at(BaseUnitIndex::length) = 1.0;
                unitDimension.at(BaseUnitIndex::mass) = 1.0;
                unitDimension.at(BaseUnitIndex::time) = -3.0;
                unitDimension.at(BaseUnitIndex::ampereIndex) = -1.0;

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<fieldSampleE>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<fieldSampleE>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<fieldSampleB>
        {
            static std::vector<double> get()
            {
                uint32_t const components = 3u;

                std::vector<double> const unit(components, sim.unit.bFieldScale());

                return unit;
            }
        };

        template<>
        struct UnitDimension<fieldSampleB>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(7, 0.0);
                unitDimension.at(BaseUnitIndex::mass) = 1.0;
                unitDimension.at(BaseUnitIndex::time) = -2.0;
                unitDimension.at(BaseUnitIndex::ampereIndex) = -1.0;

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<fieldSampleB>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<fieldSampleB>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<particleSerial>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<particleSerial>
        {
            static std::vector<scalar_64> get()
            {
                return std::vector<scalar_64>(BaseUnitCount, 0.0);
            }
        };

        template<>
        struct MacroWeightFlag<particleSerial>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<particleSerial>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<gridPositionCells>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(spatialDims, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<gridPositionCells>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<gridPositionCells>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<gridPositionCells>
        {
            static scalar_64 get()
            {
                return 0.0;
            }
        };

        template<>
        struct Unit<heldElectrons>
        {
            static std::vector<double> get()
            {
                std::vector<double> unit(1, 1.0);
                return unit;
            }
        };

        template<>
        struct UnitDimension<heldElectrons>
        {
            static std::vector<scalar_64> get()
            {
                std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);

                return unitDimension;
            }
        };

        template<>
        struct MacroWeightFlag<heldElectrons>
        {
            static bool get()
            {
                return false;
            }
        };

        template<>
        struct WeightExponent<heldElectrons>
        {
            static scalar_64 get()
            {
                return 1.0;
            }
        };

    }
}
