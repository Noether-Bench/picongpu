
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/traits/AtomicNumberResolver.hpp"
#include "plasmasim/traits/frame/ChargeTrait.hpp"

#include <acclib/static_assert.hpp>
#include <acclib/traits/FlagPresence.hpp>
#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace traits
    {
        namespace attribute
        {
            template<typename T_ParticleRef>
            HOST_DEVICE_INLINE scalar_X weightedCharge(scalar_X const weighting, T_ParticleRef const& particle)
            {
                using ParticleRef = T_ParticleRef;
                constexpr bool carriesBoundElectrons
                    = acclib::traits::TagPresence<ParticleRef, heldElectrons>::type::value;
                if constexpr(carriesBoundElectrons)
                {
                    using HasElementFlag = typename acclib::traits::FlagPresence<T_ParticleRef, protonNumbers<>>::type;
                    ACCLIB_CASSERT_MSG_TYPE(
                        Bound_electrons_need_element_flag,
                        T_ParticleRef,
                        HasElementFlag::value);
                    scalar_X const protonsPerAtom = plasmasim::traits::AtomicNumberResolver<T_ParticleRef>::type::protonCount;

                    return sim.scaledUnits.getElementaryCharge() * (particle[heldElectrons_] - protonsPerAtom) * weighting;
                }

                return traits::frame::weightedCharge<typename T_ParticleRef::PageType>() * weighting;
            }

        }
    }
}
