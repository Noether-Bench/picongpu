

#pragma once

#include "plasmasim/defines.hpp"

#include "plasmasim/particles/ionizerModels/BoundElectronSetter.hpp"

#include <acclib/static_assert.hpp>

#include <cstdint>

namespace plasmasim::particles::manipulators::singlePtcl::acc
{
    template<uint8_t T_chargeLevel>
    struct IonChargeSetter
    {
        template<typename T_IonParticle>
        HOST_DEVICE_INLINE void operator()(T_IonParticle& ion)
        {
            constexpr scalar_X neutralElectronCount
                = plasmasim::traits::AtomicNumberResolver<T_IonParticle>::type::protonCount;

            ACCLIB_CASSERT_MSG(
                Charge_exceeds_protons,
                neutralElectronCount >= static_cast<scalar_X>(T_chargeLevel));

            constexpr scalar_X targetElectronCount
                = neutralElectronCount - static_cast<scalar_X>(T_chargeLevel);

            plasmasim::particles::ionizerModels::BoundElectronSetter{}(ion, targetElectronCount);
        }
    };
}
