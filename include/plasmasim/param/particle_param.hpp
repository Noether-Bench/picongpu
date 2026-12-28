

#pragma once

#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/particles/placement/functors_iface.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/random/distributions/Uniform.hpp>

namespace plasmasim
{
    namespace particles
    {
        constexpr scalar_X MIN_MACRO_WEIGHT = 10.0;

        namespace manipulators
        {
            struct FlowParam
            {
                static constexpr scalar_64 gamma = 1.0;
                static constexpr auto flowDirection = vec3_X(1.0, 0.0, 0.0);
            };

            using SetXFlow = singlePtcl::BulkFlow<FlowParam, acclib::math::operation::Assign>;

            struct ThermalSpreadParam
            {
                static constexpr scalar_64 temperature = 0.0;
            };

            using ApplyThermalSpread = singlePtcl::ThermalSpread<ThermalSpreadParam>;

            struct ThermalSpreadFunctor
            {
                ThermalSpreadFunctor( )
                {
                }

                HOST_DEVICE_INLINE scalar_X operator()(vecD_64 const& cellCenter_SI, vec3_64 const& cellExtent_SI)
                {
                    return 0.0_X;
                }
            };

            using ApplyFreeThermalSpread = singlePtcl::FreeThermalSpread<ThermalSpreadFunctor>;

            struct WeightDoublerFunctor
            {
                template<typename T_ParticleRef>
                DEVICE_INLINE void operator()(T_ParticleRef& particle)
                {
                    particle[weighting_] *= 2.0_X;
                }
            };

            using WeightDoubler = generic::Free<WeightDoublerFunctor>;

            struct StochasticEmissionFunctor
            {
                template<typename T_RandomGenerator, typename T_ParticleRef>
                DEVICE_INLINE void operator()(T_RandomGenerator& rng, T_ParticleRef& particle)
                {
                    particle[emissionMask_] = rng() < 0.1_X;
                }
            };

            using StochasticEmission
                = generic::RandomizedFunctor<StochasticEmissionFunctor, acclib::random::distributions::Uniform<scalar_X>>;


            using ScatterInCell = singlePtcl::ScatterInCell;

            using NeutralizeCharge = singlePtcl::IonChargeSetter<0u>;

        }

        namespace placement
        {
            struct RandomStartParam
            {
                static constexpr uint32_t macroPerCellCount = NOMINAL_PARTICLES_PER_VOXEL;
            };

            using Random = StochasticImpl<RandomStartParam>;


            using ScatterInCellAndWeight = StochasticPositionWeightImpl<RandomStartParam>;

            struct LatticeParam
            {
                using particleGridShape
                    = mCT::truncateTo<mCT::Int<1, NOMINAL_PARTICLES_PER_VOXEL, 1>, spatialDims>::type;
            };

            using Quiet = LatticeImpl<LatticeParam>;

            struct FixedOffsetParam
            {
                static constexpr uint32_t macroPerCellCount = NOMINAL_PARTICLES_PER_VOXEL;

                static constexpr auto cellLocalOffset = vec3_X(0., 0., 0.);
            };

            using FixedOffset = SinglePositionImpl<FixedOffsetParam>;
        }
    }
}
