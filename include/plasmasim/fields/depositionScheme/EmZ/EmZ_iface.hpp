
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/depositionScheme/Strategy_iface.hpp"
#include "plasmasim/traits/HaloOf.hpp"

namespace plasmasim
{
    namespace currentDeposit
    {
        namespace emz
        {
            template<typename T_DepositPolicy, typename T_ChargeSpreadShape, int T_firstOffset, int T_lastOffset, uint32_t T_spaceDim = spatialDims>
            struct LineCurrentDeposit;
        }

        template<typename T_FormFactor, typename T_DepositPolicy = traits::SelectDefaultStrategy_t<>>
        struct EmZ;

        template<typename T_FormFactor, typename T_DepositPolicy = traits::SelectDefaultStrategy_t<>>
        using EZ = EmZ<T_FormFactor, T_DepositPolicy>;

        namespace traits
        {
            template<typename T_FormFactor, typename T_DepositPolicy>
            struct DepositStrategyOf<EmZ<T_FormFactor, T_DepositPolicy>>
            {
                using type = T_DepositPolicy;
            };
        }

    }

    namespace traits
    {
        template<typename T_FormFactor, typename T_DepositPolicy>
        struct HaloOf<plasmasim::currentDeposit::EmZ<T_FormFactor, T_DepositPolicy>>
        {
        private:
            using FieldUpdater = plasmasim::currentDeposit::EmZ<T_FormFactor, T_DepositPolicy>;

        public:
            using LowerHalo = typename FieldUpdater::LowerHalo;
            using UpperHalo = typename FieldUpdater::UpperHalo;
        };

    }
}
