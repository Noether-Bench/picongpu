
#pragma once

#include "plasmasim/fields/depositionScheme/FieldUpdater.hpp"
#include "plasmasim/particles/ParticleSpecies_impl.hpp"
#include "plasmasim/particles/boundary/Apply.hpp"
#include "plasmasim/traits/attribute/ChargeTrait.hpp"
#include "plasmasim/traits/attribute/IonLevelTrait.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"
#include "plasmasim/traits/frame/ChargeTrait.hpp"
#include "plasmasim/traits/frame/MassAccessor.hpp"

#include <acclib/traits/FlagTypeLookup.hpp>
#include <acclib/traits/AliasUnwrap.hpp>

namespace plasmasim
{
    namespace traits
    {
        namespace frame
        {
            template<typename T_Page>
            HOST_DEVICE_INLINE scalar_X particleMassOf()
            {
                using MassFactor = typename acclib::traits::AliasUnwrap<
                    typename acclib::traits::FlagTypeLookup<T_Page, relativeMass<>>::type>::type;

                return sim.scaledUnits.getReferenceMass() * MassFactor::sampleField();
            }

            template<typename T_Page>
            HOST_DEVICE_INLINE scalar_X weightedCharge()
            {
                using ChargeFactor = typename acclib::traits::AliasUnwrap<
                    typename acclib::traits::FlagTypeLookup<T_Page, relativeCharge<>>::type>::type;

                return sim.scaledUnits.getReferenceCharge() * ChargeFactor::sampleField();
            }

        }
    }
}
