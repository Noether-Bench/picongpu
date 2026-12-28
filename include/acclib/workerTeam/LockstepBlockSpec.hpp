
#pragma once

#include "acclib/device/threadQuery.hpp"
#include "acclib/workerTeam/Worker.hpp"
#include "acclib/traits/WorkerCountOf.hpp"
#include "acclib/types.hpp"

#include "acclib/math/vector/compile-time/Vector.hpp"

namespace acclib::workerTeam
{
    namespace detail
    {
        struct BlockLayoutAssume1D
        {
            template<typename T_LockstepBlockSpec, typename T_Backend>
            HOST_DEVICE_INLINE static auto acquireWorker(T_Backend const& acc)
            {
                return T_LockstepBlockSpec::acquireWorkerFrom1DThreads(acc);
            }
        };
    }

    template<typename T_BlockDims>
    struct LockstepBlockSpec
    {
        friend struct detail::BlockLayoutAssume1D;

        using BlockDomainSizeND = T_BlockDims;

        static constexpr uint32_t dim()
        {
            return BlockDomainSizeND::dim;
        }

        static constexpr uint32_t blockDomainSize()
        {
            return acclib::math::CT::extentProd<BlockDomainSizeND>::type::value;
        }

        static constexpr uint32_t numWorkers()
        {
            return acclib::traits::WorkerCountOf<blockDomainSize()>::value;
        }

        template<typename T_Backend>
        HOST_DEVICE_INLINE static auto acquireWorker(T_Backend const& acc)
        {
            auto const localThreadIdx = alpaka::getIdx<alpaka::Block, alpaka::Threads>(acc);
            auto const blockExtent = alpaka::getWorkDiv<alpaka::Block, alpaka::Threads>(acc);

            ALPAKA_ASSERT_ACC(blockExtent.prod() == numWorkers());

            auto const flatThreadIndex = alpaka::mapIdx<1u>(localThreadIdx, blockExtent)[0];
            return Worker<T_Backend, LockstepBlockSpec>(acc, flatThreadIndex);
        }

    private:
        template<typename T_Backend>
        HOST_DEVICE_INLINE static auto acquireWorkerFrom1DThreads(T_Backend const& acc)
        {
            [[maybe_unused]] auto const blockDim = device::blockExtentOf(acc).x();
            ALPAKA_ASSERT_ACC(blockDim == numWorkers());

            return Worker<T_Backend, LockstepBlockSpec>(acc, device::threadIndexOf(acc).x());
        }
    };

    namespace traits
    {
        template<typename T_BlockShapeConcept, typename T_EnableCheck = void>
        struct DeriveBlockConfig : std::false_type
        {
        };

        template<typename T_X, typename T_Y, typename T_Z>
        struct DeriveBlockConfig<math::CT::Vector<T_X, T_Y, T_Z>> : std::true_type
        {
            using Size = math::CT::Vector<T_X, T_Y, T_Z>;
            using type = LockstepBlockSpec<Size>;
        };

        template<typename T_BlockShapeConcept>
        struct DeriveBlockConfig<T_BlockShapeConcept, std::void_t<typename T_BlockShapeConcept::BlockDomainSizeND>>
            : std::true_type
        {
            using type = typename DeriveBlockConfig<typename T_BlockShapeConcept::BlockDomainSizeND>::type;
        };

        template<typename T_BlockShapeConcept>
        struct DeriveBlockConfig<T_BlockShapeConcept, std::enable_if_t<T_BlockShapeConcept::blockDomainSize != 0>>
            : std::true_type
        {
            using type = LockstepBlockSpec<math::CT::UInt32<T_BlockShapeConcept::blockDomainSize>>;
        };

        template<typename T_BlockShapeConcept>
        using MakeBlockLayout_t = typename DeriveBlockConfig<T_BlockShapeConcept>::type;

        template<typename T_BlockShapeConcept>
        constexpr bool hasBlockLayout_v = DeriveBlockConfig<T_BlockShapeConcept>::value;
    }

    template<uint32_t T_suggestedWorkerCount>
    HOST_DEVICE_INLINE auto makeBlockLayout()
    {
        return LockstepBlockSpec<math::CT::UInt32<T_suggestedWorkerCount>>{};
    }

    template<typename T_BlockShapeConcept>
    HOST_DEVICE_INLINE auto makeBlockLayout(T_BlockShapeConcept const&)
    {
        return traits::MakeBlockLayout_t<T_BlockShapeConcept>{};
    }

}
