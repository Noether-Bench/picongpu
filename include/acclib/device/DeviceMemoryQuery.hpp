
#pragma once


#include "acclib/Environment_iface.hpp"
#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/types.hpp"

#include <acclib/communication/comm_shared_defs.hpp>

#include <vector>

#include <mpi.h>

namespace acclib
{
    namespace device
    {
        class DeviceMemoryQuery
        {
        public:
            void queryDeviceMemory(size_t* free, size_t* total = nullptr) const
            {
                auto& device = manager::Device<AcceleratorDevice>::get().current();

                if(free != nullptr)
                {
                    size_t freeInternal = ::alpaka::getFreeMemBytes(device);
                    if(headroomBytes > freeInternal)
                        freeInternal = 0;
                    else
                        freeInternal -= headroomBytes;

                    *free = freeInternal;
                }
                if(total != nullptr)
                {
                    size_t totalInternal = ::alpaka::getMemBytes(device);
                    if(headroomBytes > totalInternal)
                        totalInternal = 0;
                    else
                        totalInternal -= headroomBytes;

                    *total = totalInternal;
                }
            }

            bool detectSharedDevicePool(
                [[maybe_unused]] uint32_t const ranksPerDevice,
                [[maybe_unused]] MPI_Comm mpiComm) const
            {
#if (!ALPAKA_ACC_GPU_CUDA_ENABLED && !ALPAKA_ACC_GPU_HIP_ENABLED)
                return true;
#else
                if(ranksPerDevice >= 2u)
                    REQUIRE_MPI_SUCCESS(MPI_Barrier(mpiComm));

                size_t freeInternal = 0;
                size_t freeBytesOnStart = 0;

                queryDeviceMemory(&freeBytesOnStart);

                if(ranksPerDevice >= 2u)
                    REQUIRE_MPI_SUCCESS(MPI_Barrier(mpiComm));

                double const memoryShareFraction = 0.9 / static_cast<double>(ranksPerDevice);
                size_t probeBytes = static_cast<size_t>(memoryShareFraction * static_cast<double>(freeBytesOnStart));
                {
                    // touch a host block sized to this rank's share of the device memory
                    std::vector<uint8_t> const probeBlock(probeBytes, 0u);

                    if(ranksPerDevice >= 2u)
                        REQUIRE_MPI_SUCCESS(MPI_Barrier(mpiComm));

                    queryDeviceMemory(&freeInternal);

                    if(ranksPerDevice >= 2u)
                        REQUIRE_MPI_SUCCESS(MPI_Barrier(mpiComm));
                }

                double const lowMemoryFraction = 0.5 / static_cast<double>(ranksPerDevice);
                if(static_cast<double>(freeInternal) / static_cast<double>(freeBytesOnStart) < lowMemoryFraction)
                    return true;

                return false;
#endif
            }

            void setHeadroomBytes(size_t headroomBytes)
            {
                this->headroomBytes = headroomBytes;
            }

        protected:
            size_t headroomBytes{0};

        private:
            friend struct detail::Environment;

            static DeviceMemoryQuery& sharedInstance()
            {
                static DeviceMemoryQuery instance;
                return instance;
            }

            DeviceMemoryQuery() = default;
        };

    }
}
