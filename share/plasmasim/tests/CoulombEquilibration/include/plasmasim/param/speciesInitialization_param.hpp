

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

#ifndef PARAM_SEED_ELECTRONS
#    define PARAM_SEED_ELECTRONS CellVertex1000ppc
#endif
#ifndef PARAM_SEED_IONS
#    define PARAM_SEED_IONS CellVertex1000ppc
#endif

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::PARAM_SEED_ELECTRONS, SpeciesElectron>,
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::PARAM_SEED_IONS, IonSpecies>,
            Manipulate<manipulators::AddThermalElectrons, SpeciesElectron>,
            Manipulate<manipulators::AddThermalIons, IonSpecies>>;
    }
}
