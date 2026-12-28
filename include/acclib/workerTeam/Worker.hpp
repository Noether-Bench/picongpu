
#pragma once

#include "acclib/device/threadQuery.hpp"
#include "acclib/types.hpp"

namespace acclib::workerTeam
{
    template<typename T_BlockDims>
    struct LockstepBlockSpec;

    template<typename T_Backend, typename T_LockstepBlockSpec>
    class Worker
    {
    private:
        ACCLIB_ALIGN(m_workerOrdinal, uint32_t const);
        T_Backend const& m_acc;

        template<typename T_BlockSetup>
        friend struct LockstepBlockSpec;

        HOST_DEVICE_INLINE Worker(T_Backend const& acc, uint32_t const workerOrdinal) : m_workerOrdinal(std::move(workerOrdinal)), m_acc(acc)
        {
        }

    public:
        Worker(Worker const&) = default;

        Worker& operator=(Worker const&) = delete;

        using Acc = T_Backend;

        HOST_DEVICE_INLINE auto& getAccelerator() const
        {
            return m_acc;
        }

        static constexpr uint32_t numWorkers()
        {
            return T_LockstepBlockSpec::numWorkers();
        }

        using BlockDomainSizeND = typename T_LockstepBlockSpec::BlockDomainSizeND;

        static constexpr uint32_t blockDomainSize()
        {
            return T_LockstepBlockSpec::blockDomainSize();
        }

        HOST_DEVICE_INLINE auto blockDomainSizeND() const
        {
            return BlockDomainSizeND::toRuntimeVector();
        };

        HOST_DEVICE_INLINE auto gridDomainSizeND() const
        {
            return device::gridExtentOf(getAccelerator());
        }

        HOST_DEVICE_INLINE auto gridDomainBlockCount() const
        {
            return gridDomainSizeND().componentProduct();
        }

        HOST_DEVICE_INLINE auto blockDomainIndexND() const
        {
            return device::blockIndexOf(getAccelerator());
        }

        HOST_DEVICE_INLINE auto blockDomainLinearIndex() const
        {
            return acclib::math::linearize(gridDomainSizeND(), blockDomainIndexND());
        }

        HOST_DEVICE_INLINE void sync() const
        {
            alpaka::syncBlockThreads(m_acc);
        }

        HOST_DEVICE_INLINE uint32_t workerOrdinal() const
        {
            return m_workerOrdinal;
        }
    };
}
