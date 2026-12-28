
#pragma once

#include "plasmasim/particles/shapes.hpp"

#include <acclib/kernel/operation/Atomic.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        namespace strategy
        {
            namespace detail
            {
                constexpr int clampWorkersPerElem(int const multiplicator)
                {
                    if (multiplicator >= 1) { return multiplicator; } else { return 1; };
                }

                struct LoopShapePolicy
                {
                    template<typename T_WeightingFunction>
                    using OuterAxisShape = shapes::Jit<T_WeightingFunction>;
                    template<typename T_WeightingFunction>
                    using MiddleAxisShape = shapes::Cached<T_WeightingFunction>;
                    template<typename T_WeightingFunction>
                    using InnerAxisShape = shapes::Cached<T_WeightingFunction>;
                };
            }

            struct StridedCachedTileCells : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = true;
                static constexpr bool stridedTiling = true;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Threads>;
                using GridCombineOp = acclib::math::operation::Add;
                static constexpr int workersPerElem = 1;
            };

            template<int T_workersPerElem>
            struct StridedCachedTileCellsScaled : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = true;
                static constexpr bool stridedTiling = true;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Threads>;
                using GridCombineOp = acclib::math::operation::Add;
                static constexpr int workersPerElem = detail::clampWorkersPerElem(T_workersPerElem);
            };


            struct CachedTileCells : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = true;
                static constexpr bool stridedTiling = false;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Threads>;
                using GridCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Blocks>;
                static constexpr int workersPerElem = 1;
            };

            template<int T_workersPerElem>
            struct CachedTileCellsScaled : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = true;
                static constexpr bool stridedTiling = false;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Threads>;
                using GridCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Blocks>;
                static constexpr int workersPerElem = detail::clampWorkersPerElem(T_workersPerElem);
            };


            struct NonCachedTileCells : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = false;
                static constexpr bool stridedTiling = false;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Blocks>;
                using GridCombineOp = void;
                static constexpr int workersPerElem = 1;
            };

            template<int T_workersPerElem>
            struct NonCachedTileCellsScaled : detail::LoopShapePolicy
            {
                static constexpr bool usesBlockStaging = false;
                static constexpr bool stridedTiling = false;
                using BlockCombineOp = kernel::operation::Atomic<::alpaka::AtomicAdd, ::alpaka::hierarchy::Blocks>;
                using GridCombineOp = void;
                static constexpr int workersPerElem = detail::clampWorkersPerElem(T_workersPerElem);
            };


        }

        namespace traits
        {
            template<typename T_Scheme>
            struct DepositStrategyOf;

            template<typename T_Scheme>
            using SelectStrategy_t = typename DepositStrategyOf<T_Scheme>::type;

            template<typename T_Backend = acclib::Acc<spatialDims>>
            struct SelectDefaultStrategy
            {
                using type = strategy::StridedCachedTileCells;
            };

            template<typename T_Backend = acclib::Acc<spatialDims>>
            using SelectDefaultStrategy_t = typename SelectDefaultStrategy<T_Backend>::type;

#if (ALPAKA_ACC_GPU_CUDA_ENABLED)
            template<typename... T_Args>
            struct SelectDefaultStrategy<alpaka::AccGpuUniformCudaHipRt<alpaka::ApiCudaRt, T_Args...>>
            {
                using type = strategy::CachedTileCells;
            };
#endif

#if (ALPAKA_ACC_GPU_HIP_ENABLED)
            template<typename... T_Args>
            struct SelectDefaultStrategy<alpaka::AccGpuUniformCudaHipRt<alpaka::ApiHipRt, T_Args...>>
            {
                using type = strategy::CachedTileCellsScaled<2>;
            };
#endif

        }
    }
}
