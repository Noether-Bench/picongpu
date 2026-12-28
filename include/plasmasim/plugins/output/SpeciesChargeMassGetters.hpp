
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/BaseUnitIndex.hpp"
#include "plasmasim/traits/frame/ChargeTrait.hpp"
#include "plasmasim/traits/frame/MassAccessor.hpp"

#include <acclib/traits/FlagPresence.hpp>

#include <type_traits>

namespace plasmasim
{
    namespace plugins
    {
        namespace output
        {
            template<typename T_PageType>
            struct ChargeRatioOrZero
            {
                static constexpr bool chargeRatioPresent = acclib::traits::FlagPresence<T_PageType, relativeCharge<>>::type::value;

                template<typename T_DeferTag = scalar_X>
                typename std::enable_if<chargeRatioPresent, T_DeferTag>::type operator()() const
                {
                    return traits::frame::weightedCharge<T_PageType>();
                }

                template<typename T_DeferTag = scalar_X>
                typename std::enable_if<!chargeRatioPresent, T_DeferTag>::type operator()() const
                {
                    return scalar_X(0.);
                }

                std::vector<scalar_64> dimension() const
                {
                    std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                    unitDimension.at(BaseUnitIndex::ampereIndex) = 1.0;
                    unitDimension.at(BaseUnitIndex::time) = 1.0;

                    return unitDimension;
                }
            };

            template<typename T_PageType>
            struct MassRatioOrZero
            {
                static constexpr bool massRatioPresent = acclib::traits::FlagPresence<T_PageType, relativeMass<>>::type::value;

                template<typename T_DeferTag = scalar_X>
                typename std::enable_if<massRatioPresent, T_DeferTag>::type operator()() const
                {
                    return plasmasim::traits::frame::particleMassOf<T_PageType>();
                }

                template<typename T_DeferTag = scalar_X>
                typename std::enable_if<!massRatioPresent, T_DeferTag>::type operator()() const
                {
                    return scalar_X(0.);
                }

                std::vector<scalar_64> dimension() const
                {
                    std::vector<scalar_64> unitDimension(BaseUnitCount, 0.0);
                    unitDimension.at(BaseUnitIndex::mass) = 1.0;

                    return unitDimension;
                }
            };
        }
    }
}
