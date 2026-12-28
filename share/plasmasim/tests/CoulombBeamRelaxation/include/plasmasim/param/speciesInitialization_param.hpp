

#pragma once

#include "plasmasim/particles/InitOperators.hpp"

#ifndef PARAM_FLOW_ELECTRONS
#    define PARAM_FLOW_ELECTRONS SetFastFlow
#endif
#ifndef PARAM_ION_CHARGE_STATE
#    define PARAM_ION_CHARGE_STATE IonChargeSingle
#endif

namespace plasmasim
{
    namespace particles
    {
        using InitSequence = acclib::mp_list<
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::CellVertex100ppc, ElectronsSparse>,
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::CellVertex1000ppc, ElectronsDense>,
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::CellVertex100ppc, IonsSparse>,
            SpeciesDensityInit<speciesProfiles::UniformProfile, placement::CellVertex1000ppc, IonsDense>,
            Manipulate<manipulators::AddThermalElectrons, ElectronsSparse>,
            Manipulate<manipulators::AddThermalElectrons, ElectronsDense>,
            Manipulate<manipulators::AddThermalIons, IonsSparse>,
            Manipulate<manipulators::AddThermalIons, IonsDense>,
            Manipulate<manipulators::PARAM_FLOW_ELECTRONS, ElectronsSparse>,
            Manipulate<manipulators::PARAM_FLOW_ELECTRONS, ElectronsDense>,
            Manipulate<manipulators::PARAM_ION_CHARGE_STATE, IonsSparse>,
            Manipulate<manipulators::PARAM_ION_CHARGE_STATE, IonsDense>>;

    }
}
