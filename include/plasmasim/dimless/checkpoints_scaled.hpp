
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"

namespace plasmasim
{
    using CoreSnapshotFieldSeq = MakeList_t<ElectricField, MagneticField>;

    using ExtraSnapshotFieldSeq = MakeList_t<fields::sponge::pml::ElectricField, fields::sponge::pml::MagneticField>;

    using SnapshotSpeciesSeq = AllSpeciesList;

    using SnapshotFieldSeq = MakeList_t<CoreSnapshotFieldSeq, ExtraSnapshotFieldSeq>;
}
