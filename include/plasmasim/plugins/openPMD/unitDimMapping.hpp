
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"

#    include <map>
#    include <vector>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        inline auto makeUnitDimMap(std::vector<scalar_64> const& unitDimension)
        {
            ACCLIB_ASSERT(unitDimension.size() == 7);
            constexpr ::openPMD::UnitDimension siBaseDimensions[7]
                = {::openPMD::UnitDimension::L,
                   ::openPMD::UnitDimension::M,
                   ::openPMD::UnitDimension::T,
                   ::openPMD::UnitDimension::I,
                   ::openPMD::UnitDimension::theta,
                   ::openPMD::UnitDimension::N,
                   ::openPMD::UnitDimension::J};
            std::map<::openPMD::UnitDimension, double> unitDimMap;
            for(unsigned i = 0; i < 7; ++i)
            {
                unitDimMap[siBaseDimensions[i]] = unitDimension[i];
            }

            return unitDimMap;
        }
    }
}

#endif
