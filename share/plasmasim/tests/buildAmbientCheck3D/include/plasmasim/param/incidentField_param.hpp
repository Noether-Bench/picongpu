

#pragma once

#include "plasmasim/fields/injectedFieldModule/profiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            class NullIncidentField
            {
            public:
                HOST_INLINE NullIncidentField(scalar_X const  , vec3_64 const  )
                {
                }

                HOST_DEVICE_INLINE vec3_X operator()(vecD_X const& gridPositionCells) const
                {
                    return vec3_X::create(0);
                }
            };

            using AllPulseProfiles = MakeList_t<
                profiles::SpectralPhasePulse<>,
                profiles::Free<NullIncidentField, NullIncidentField>,
                profiles::BeamPulse<>,
                profiles::FlatWavefront<>,
                profiles::SineRamp<>,
                profiles::TransversalPulseProfile<>>;

            using XLow = profiles::None;
            using XHigh = profiles::None;
            using YLow = profiles::None;
            using YHigh = profiles::None;
            using ZLow = profiles::None;
            using ZHigh = AllPulseProfiles;

            constexpr int32_t SURFACE_OFFSETS[3][2] = {
                {16, -16},
                {16, -16},
                {16, -16}
            };

        }
    }
}
