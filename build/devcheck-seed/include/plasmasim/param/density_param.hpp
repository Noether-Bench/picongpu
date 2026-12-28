#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        using Flat = UniformImpl;

        struct FlankParam
        {
            static constexpr scalar_X exponentScale = -1.0;
            static constexpr scalar_X exponentPower = 2.0;
            static constexpr uint32_t emptyCellsY = 4;
            static constexpr scalar_64 leftLobeCenter_SI = 2.0e-5;
            static constexpr scalar_64 rightLobeCenter_SI = 3.0e-5;
            static constexpr scalar_64 leftLobeWidth_SI = 4.0e-6;
            static constexpr scalar_64 rightLobeWidth_SI = 6.0e-6;
            static constexpr scalar_X densityScale = 1._X;
        };
        using Flank = GaussFlankImpl<FlankParam>;

        struct RampParam
        {
            static constexpr uint32_t emptyCellsY = 4;
            static constexpr scalar_64 rampTopY_SI = 2.0e-5;
            static constexpr scalar_64 rampSlope_SI = 5.0e4;
            static constexpr scalar_64 rampDecay_SI = -2.0e5;
            static constexpr scalar_64 rampOffset = 0.0;
        };
        using Ramp = RampDecayImpl<RampParam>;

        struct ShellParam
        {
            static constexpr uint32_t emptyCellsY = 4;
            static constexpr scalar_64 outerRadius_SI = 8.0e-6;
            static constexpr scalar_64 innerRadius_SI = 2.0e-6;
            static constexpr vecD_64 profileOrigin_SI = vec3_64(1.6e-5, 2.0e-5, 1.2e-5).shrink<spatialDims>();
            static constexpr scalar_64 flankSteepness_SI = 1.0e6;
        };
        using Shell = SphereEdgesImpl<ShellParam>;

        struct BlobParam
        {
            static constexpr scalar_X exponentScale = -0.5;
            static constexpr scalar_X exponentPower = 2.0;
            static constexpr uint32_t emptyCellsY = 4;
            static constexpr vecD_64 profileOrigin_SI = vec3_64(1.6e-5, 2.0e-5, 1.2e-5).shrink<spatialDims>();
            static constexpr vecD_64 blobWidth_SI = vec3_64(3.0e-6, 4.0e-6, 2.0e-6).shrink<spatialDims>();
        };
        using Blob = RadialCloudImpl<BlobParam>;

        struct JetParam
        {
            static constexpr vec3_64 jetOrigin_SI{1.6e-5, 2.0e-5, 1.2e-5};
            static constexpr vec3_X jetDirection{0.0_X, 1.0_X, 1.0_X};
            static constexpr scalar_64 jetRadius_SI = 5.0e-6;
            static constexpr scalar_X densityScale = static_cast<scalar_X>(1.0_X);
            static constexpr scalar_64 rampLength_SI = 1.0e-6;
            static constexpr scalar_64 rampCutoff_SI = 6.0e-6;
        };
        using Jet = JetProfileImpl<JetParam>;

        struct SharpJetParam : JetParam
        {
            static constexpr scalar_64 rampLength_SI = 0.0;
        };
        using SharpJet = JetProfileImpl<SharpJetParam>;

        using Sparse = SubsampledGridImpl<mCT::UInt32<2, 2, 3>>;
    }
}
