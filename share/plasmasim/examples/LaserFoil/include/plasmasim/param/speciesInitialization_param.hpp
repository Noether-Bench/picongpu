

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::RampedFoilProfile, placement::Random, SpeciesH>,
            ModifyDerive<manipulators::binary::ReweightByDensity, SpeciesH, SpeciesC>,
            ModifyDerive<manipulators::binary::ReweightByDensity, SpeciesH, SpeciesN>,
            Manipulate<manipulators::singlePtcl::ScatterInCell, SpeciesC>,
            Manipulate<manipulators::singlePtcl::ScatterInCell, SpeciesN>,
            Manipulate<manipulators::DoublyIonized, SpeciesC>,
            Manipulate<manipulators::DoublyIonized, SpeciesN>,
            Derive<SpeciesH, SpeciesElectron>,
            ModifyDerive<manipulators::binary::ReweightByFreeElectrons, SpeciesC, SpeciesElectron>,
            ModifyDerive<manipulators::binary::ReweightByFreeElectrons, SpeciesN, SpeciesElectron>,
            SpeciesDensityInit<speciesProfiles::EveryFourthCellProfile, placement::FixedOffset, SamplerSpecies>>;

    }
}
