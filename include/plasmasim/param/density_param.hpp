

#pragma once

#include "plasmasim/particles/speciesProfiles/profiles_iface.hpp"

namespace plasmasim
{
    namespace speciesProfiles
    {
        struct GaussianGasParam
        {
            static constexpr scalar_X exponentScale = -1.0;
            static constexpr scalar_X exponentPower = 4.0;

            static constexpr uint32_t emptyCellsY = 50;

            static constexpr scalar_64 leftLobeCenter_SI = 4.62e-5;
            static constexpr scalar_64 rightLobeCenter_SI = 4.62e-5;

            static constexpr scalar_64 leftLobeWidth_SI = 4.62e-5;
            static constexpr scalar_64 rightLobeWidth_SI = 4.62e-5;

            static constexpr scalar_X densityScale = 1._X;
        };

        using Gaussian = GaussFlankImpl<GaussianGasParam>;


        using UniformProfile = UniformImpl;

 \

        struct ExponentialRampParam
        {
            static constexpr uint32_t emptyCellsY = 50;

            static constexpr scalar_64 rampTopY_SI = 1.0e-3;


            static constexpr scalar_64 rampSlope_SI = 1.0e-3;

            static constexpr scalar_64 rampDecay_SI = 1.0e-3;

            static constexpr scalar_64 rampOffset = 0.0;
        };

        using ExponentialRampProfile = RampDecayImpl<ExponentialRampParam>;

        struct GaussianBlobParam
        {
            static constexpr scalar_X exponentScale = -0.5;
            static constexpr scalar_X exponentPower = 2.0;

            static constexpr uint32_t emptyCellsY = 50;

            static constexpr vecD_64 profileOrigin_SI = vec3_64(1.134e-5, 1.134e-5, 1.134e-5).shrink<spatialDims>();

            static constexpr vecD_64 blobWidth_SI = vec3_64(7.0e-6, 7.0e-6, 7.0e-6).shrink<spatialDims>();
        };

        using GaussianBlob = RadialCloudImpl<GaussianBlobParam>;

        struct SphereEdgeParam
        {
            static constexpr uint32_t emptyCellsY = 50;

            static constexpr scalar_64 outerRadius_SI = 1.0e-3;

            static constexpr scalar_64 innerRadius_SI = 0.0;

            static constexpr vecD_64 profileOrigin_SI = vec3_64(8.0e-3, 8.0e-3, 8.0e-3).shrink<spatialDims>();

            static constexpr scalar_64 flankSteepness_SI = 1.0e3;
        };

        using SphereEdgeProfile = SphereEdgesImpl<SphereEdgeParam>;

        struct CylinderJetParam
        {
            static constexpr vec3_64 jetOrigin_SI{8.0e-6, 8.0e-6, 1.0e-5};

            static constexpr vec3_X jetDirection{0.0_X, 0.0_X, 1.0_X};

            static constexpr scalar_64 jetRadius_SI = 2.2e-6;

            static constexpr scalar_X densityScale = static_cast<scalar_X>(1.0_X);

            static constexpr scalar_64 rampLength_SI = 1.0e-8;

            static constexpr scalar_64 rampCutoff_SI = 7.0e-8;
        };

        using CylinderJetProfile = JetProfileImpl<CylinderJetParam>;

        using SparseCellSampler = SubsampledGridImpl<mCT::UInt32<4, 4, 4>>;

        struct DensityFromFileParam
        {
            static constexpr char const* filename = "speciesDensity.h5";

            static constexpr char const* meshLabel = "e_density";

            static constexpr uint32_t iteration = 0;

            static constexpr NdVector<spatialDims> offset = NdVector<AXES3>(0, 0, 0).shrink<spatialDims>();

            static constexpr scalar_X fillValue = 0.0_X;
        };


#if (ENABLE_PARTICLE_MESH_DATA == 1)
        using DensityFromFile = FileDensityImpl<DensityFromFileParam>;
#endif


        struct ArbitraryFormulaFunctor
        {
            HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
            {
                scalar_64 const y(cellCenter_SI.y() * 1000.0);

                scalar_X s = 1.0_X - 5.0_X * math::abs(y - 0.2_X);


                s *= scalar_X(s >= 0.0);
                return s;
            }
        };

        using ArbitraryFormulaProfile = UserFormulaImpl<ArbitraryFormulaFunctor>;
    }
}
