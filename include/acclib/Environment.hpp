
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/assert.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/dataHandling/DatasetRegistry.hpp"
#include "acclib/device/DeviceMemoryQuery.hpp"
#include "acclib/eventHub/eventHub.hpp"
#include "acclib/eventHub/events/FencePool.hpp"
#include "acclib/eventHub/queues/QueueRing.hpp"
#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"
#include "acclib/mappings/simulation/GridPartition.hpp"
#include "acclib/particles/tasks/ParticleTaskMaker.hpp"
#include "acclib/moduleSystem/ModuleConnector.hpp"
#include "acclib/runControl/RunDescription.hpp"

#include <mpi.h>

namespace acclib
{
    namespace detail
    {
        struct Environment
        {
            Environment() = default;

            void finalize()
            {
                RuntimeState::sharedInstance().finalize();
            }

            HOST_INLINE acclib::QueueRing& QueueRing();

            HOST_INLINE acclib::CommunicatorHolder& CommunicatorHolder();

            HOST_INLINE acclib::Factory& Factory();

            HOST_INLINE acclib::FencePool& FencePool();

            HOST_INLINE acclib::ParticleTaskMaker& ParticleTaskMaker();

            HOST_INLINE acclib::DatasetRegistry& DatasetRegistry();

            HOST_INLINE acclib::ModuleConnector& ModuleConnector();

            HOST_INLINE device::DeviceMemoryQuery& DeviceMemoryQuery();

            HOST_INLINE runControl::RunDescription& RunDescription();
        };
    }

    template<uint32_t T_spaceDim>
    class Environment : public detail::Environment
    {
    public:
        HOST_INLINE void enableDeviceDirectComm();

        HOST_INLINE bool isDeviceDirectComm() const;

        HOST_INLINE acclib::DomainDecomposer<T_spaceDim>& DomainDecomposer();

        HOST_INLINE acclib::GridPartition<T_spaceDim>& GridPartition();

        static Environment<T_spaceDim>& get()
        {
            static Environment<T_spaceDim> instance;
            return instance;
        }

        HOST_INLINE void bindDevices(NdVector<T_spaceDim> devices, NdVector<T_spaceDim> periodicFlags);

        HOST_INLINE void setupGridLayout(
            NdVector<T_spaceDim> wholeDomainCells,
            NdVector<T_spaceDim> localPatchSize,
            NdVector<T_spaceDim> subDomainOrigin);

        Environment(Environment const&) = delete;

        Environment& operator=(Environment const&) = delete;

    private:
        Environment() = default;

        ~Environment() = default;
    };

}

#include "acclib/Runtime_impl.hpp"
