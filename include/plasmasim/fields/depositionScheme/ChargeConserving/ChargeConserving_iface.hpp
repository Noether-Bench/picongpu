
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/depositionScheme/Strategy_iface.hpp"
#include "plasmasim/traits/HaloOf.hpp"

namespace plasmasim
{
    namespace currentDeposit
    {
        template<
            typename T_FormFactor,
            typename T_DepositPolicy = traits::SelectDefaultStrategy_t<>,
            uint32_t T_spaceDim = spatialDims>
        struct ChargeConserving;

        namespace traits
        {
            template<typename T_FormFactor, typename T_DepositPolicy, uint32_t T_spaceDim>
            struct DepositStrategyOf<ChargeConserving<T_FormFactor, T_DepositPolicy, T_spaceDim>>
            {
                using type = T_DepositPolicy;
            };
        }
    }

    namespace traits
    {
        template<typename T_FormFactor, typename T_DepositPolicy, uint32_t T_spaceDim>
        struct HaloOf<plasmasim::currentDeposit::ChargeConserving<T_FormFactor, T_DepositPolicy, T_spaceDim>>
        {
        private:
            using FieldUpdater = plasmasim::currentDeposit::ChargeConserving<T_FormFactor, T_DepositPolicy, T_spaceDim>;

        public:
            using LowerHalo = typename FieldUpdater::LowerHalo;
            using UpperHalo = typename FieldUpdater::UpperHalo;
        };

    }

}
