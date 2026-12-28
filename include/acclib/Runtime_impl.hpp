
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/backendHelper/Device.hpp"
#include "acclib/backendHelper/acc.hpp"
#include "acclib/attribute/FunctionQualifiers.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/types.hpp"

#include <stdexcept>


#if !defined(DEVICE_RUNTIME_API)
#    include "acclib/preprocFunctions.hpp"
#    if (ALPAKA_LANG_CUDA)
#        define DEVICE_RUNTIME_API(name) ACCLIB_JOIN(cuda, name)
#    elif (ALPAKA_LANG_HIP)
#        define DEVICE_RUNTIME_API(name) ACCLIB_JOIN(hip, name)
#    endif
#endif

namespace acclib
{
    namespace detail
    {
        acclib::QueueRing& Environment::QueueRing()
        {
            ACCLIB_ASSERT_MSG(
                RuntimeState::sharedInstance().isDeviceChosen(),
                "Environment< DIM >::bindDevices() must be called before this method!");
            return QueueRing::sharedInstance();
        }

        acclib::CommunicatorHolder& Environment::CommunicatorHolder()
        {
            ACCLIB_ASSERT_MSG(
                RuntimeState::sharedInstance().isMpiReady(),
                "Environment< DIM >::bindDevices() must be called before this method!");
            return CommunicatorHolder::sharedInstance();
        }

        acclib::Factory& Environment::Factory()
        {
            ACCLIB_ASSERT_MSG(
                RuntimeState::sharedInstance().isMpiReady()
                    && RuntimeState::sharedInstance().isDeviceChosen(),
                "Environment< DIM >::bindDevices() must be called before this method!");
            return Factory::sharedInstance();
        }

        acclib::FencePool& Environment::FencePool()
        {
            ACCLIB_ASSERT_MSG(
                RuntimeState::sharedInstance().isDeviceChosen(),
                "Environment< DIM >::bindDevices() must be called before this method!");
            return FencePool::sharedInstance();
        }

        acclib::ParticleTaskMaker& Environment::ParticleTaskMaker()
        {
            return ParticleTaskMaker::sharedInstance();
        }

        acclib::DatasetRegistry& Environment::DatasetRegistry()
        {
            return DatasetRegistry::sharedInstance();
        }

        acclib::ModuleConnector& Environment::ModuleConnector()
        {
            return ModuleConnector::sharedInstance();
        }

        device::DeviceMemoryQuery& Environment::DeviceMemoryQuery()
        {
            ACCLIB_ASSERT_MSG(
                RuntimeState::sharedInstance().isDeviceChosen(),
                "Environment< DIM >::bindDevices() must be called before this method!");
            return device::DeviceMemoryQuery::sharedInstance();
        }

        runControl::RunDescription& Environment::RunDescription()
        {
            return runControl::RunDescription::sharedInstance();
        }

    }

    template<uint32_t T_spaceDim>
    void Environment<T_spaceDim>::enableDeviceDirectComm()
    {
        detail::RuntimeState::sharedInstance().enableDeviceDirectComm();
    }

    template<uint32_t T_spaceDim>
    bool Environment<T_spaceDim>::isDeviceDirectComm() const
    {
        return detail::RuntimeState::sharedInstance().isDeviceDirectComm();
    }

    template<uint32_t T_spaceDim>
    acclib::DomainDecomposer<T_spaceDim>& Environment<T_spaceDim>::DomainDecomposer()
    {
        ACCLIB_ASSERT_MSG(
            detail::RuntimeState::sharedInstance().isMpiReady(),
            "Environment< DIM >::bindDevices() must be called before this method!");
        return acclib::DomainDecomposer<T_spaceDim>::sharedInstance();
    }

    template<uint32_t T_spaceDim>
    acclib::GridPartition<T_spaceDim>& Environment<T_spaceDim>::GridPartition()
    {
        ACCLIB_ASSERT_MSG(
            detail::RuntimeState::sharedInstance().isLayoutSet(),
            "Environment< DIM >::setupGridLayout() must be called before this method!");
        return acclib::GridPartition<T_spaceDim>::sharedInstance();
    }

    template<uint32_t T_spaceDim>
    void Environment<T_spaceDim>::bindDevices(NdVector<T_spaceDim> devices, NdVector<T_spaceDim> periodicFlags)
    {
        detail::RuntimeState::sharedInstance().init();

        DomainDecomposer().init(devices, periodicFlags);

        CommunicatorHolder();

        detail::RuntimeState::sharedInstance().setDevice(static_cast<int>(DomainDecomposer().getNodeLocalRank()));

        QueueRing().activate();

        DeviceMemoryQuery();

        RunDescription();
    }

    template<uint32_t T_spaceDim>
    void Environment<T_spaceDim>::setupGridLayout(
        NdVector<T_spaceDim> wholeDomainCells,
        NdVector<T_spaceDim> localPatchSize,
        NdVector<T_spaceDim> subDomainOrigin)
    {
        ACCLIB_ASSERT_MSG(
            detail::RuntimeState::sharedInstance().isMpiReady(),
            "Environment< DIM >::bindDevices() must be called before this method!");

        detail::RuntimeState::sharedInstance().m_layoutSet = true;

        GridPartition().init(localPatchSize, wholeDomainCells, subDomainOrigin);

        DatasetRegistry();

        ModuleConnector();
    }

    namespace detail
    {
        void RuntimeState::init()
        {
            m_mpiReady = true;

            char const* threaded_mpi_setting = std::getenv("CODE_USE_THREADED_MPI");
            if(threaded_mpi_setting)
            {
                int mpi_thread_support{};
                if(strcmp(threaded_mpi_setting, "MPI_THREAD_SINGLE") == 0)
                {
                    mpi_thread_support = MPI_THREAD_SINGLE;
                }
                else if(strcmp(threaded_mpi_setting, "MPI_THREAD_FUNNELED") == 0)
                {
                    mpi_thread_support = MPI_THREAD_FUNNELED;
                }
                else if(strcmp(threaded_mpi_setting, "MPI_THREAD_SERIALIZED") == 0)
                {
                    mpi_thread_support = MPI_THREAD_SERIALIZED;
                }
                else if(strcmp(threaded_mpi_setting, "MPI_THREAD_MULTIPLE") == 0)
                {
                    mpi_thread_support = MPI_THREAD_MULTIPLE;
                }
                else
                {
                    throw std::runtime_error(
                        "Environment variable CODE_USE_THREADED_MPI must be one of MPI_THREAD_SINGLE, "
                        "MPI_THREAD_FUNNELED, MPI_THREAD_SERIALIZED or MPI_THREAD_MULTIPLE.");
                }
                int provided;
                REQUIRE_MPI_SUCCESS(MPI_Init_thread(nullptr, nullptr, mpi_thread_support, &provided));
                if(provided != mpi_thread_support)
                {
                    std::cerr << "[MPI_Init_thread] Provided level '" << provided << "' differs from required level '"
                              << mpi_thread_support << "'. Will go on.\n";
                }
            }
            else
            {
                REQUIRE_MPI_SUCCESS(MPI_Init(nullptr, nullptr));
            }
        }

        void RuntimeState::finalize()
        {
            if(m_mpiReady)
            {
                eventHub::drainAllTasks();
                alpaka::wait(manager::Device<AcceleratorDevice>::get().current());
                m_mpiReady = false;
                REQUIRE_MPI_SUCCESS(MPI_Finalize());
            }
        }

        void RuntimeState::setDevice(int deviceOrdinal)
        {
            int deviceCount = manager::Device<AcceleratorDevice>::get().count();

#if (ALPAKA_LANG_CUDA || ALPAKA_COMP_HIP)
            if(deviceCount < 1)
            {
                throw std::runtime_error("no capable alpaka compute devices detected");
            }
#endif

            int maxRetries = deviceCount;
            bool deviceChosen = false;

            for(int deviceAttempt = 0; deviceAttempt < maxRetries; ++deviceAttempt)
            {
                bool attemptFailed = false;

                int const candidateDevice = (deviceAttempt + deviceOrdinal) % deviceCount;

                log<libLog::DEVICE_RUNTIME>("Trying to allocate device %1%.") % candidateDevice;

#if (ALPAKA_LANG_CUDA || ALPAKA_LANG_HIP)
#    if (ALPAKA_LANG_CUDA)
                int computeMode = 0;
                cudaError_t err = cudaDeviceGetAttribute(&computeMode, cudaDevAttrComputeMode, candidateDevice);
#    elif (ALPAKA_LANG_HIP)
                hipDeviceProp_t devProp;
                hipError_t err = hipGetDeviceProperties(&devProp, candidateDevice);
                auto computeMode = devProp.computeMode;

#    endif

                if(err != DEVICE_RUNTIME_API(Success))
                    throw std::runtime_error("Error reading device properties.");

                if(computeMode == DEVICE_RUNTIME_API(ComputeModeDefault))
                {
                    maxRetries = 1;
                    log<libLog::DEVICE_RUNTIME>("Device %1% is running in default mode.") % candidateDevice;
                }
#endif

                try
                {
                    manager::Device<AcceleratorDevice>::get().device(candidateDevice);
                }
                catch(std::system_error const& e)
                {
                    attemptFailed = true;
                }

                if(!attemptFailed)
                {
                    try
                    {
                        auto probeQueue = AcceleratorDeviceQueue(manager::Device<AcceleratorDevice>::get().current());
                    }
                    catch(std::system_error const& e)
                    {
                        attemptFailed = true;
                    }
                }

                if(!attemptFailed)
                {
                    deviceChosen = true;

                    break;
                }
                else
                {
                    log<libLog::DEVICE_RUNTIME>("Device %1% already in use, try next.") % candidateDevice;
                    continue;
                }
            }
            if(!deviceChosen)
            {
                std::cerr << "Failed to select one of the " << deviceCount << " devices." << std::endl;
                throw std::runtime_error("Compute device selection failed.");
            }

            manager::Device<CpuDevice>::get().device();
            m_deviceChosen = true;
        }

    }
}

#if !defined(ACCLIB_NO_TPP_INCLUDE)
#    include "acclib/eventHub/tasks/Spawner_impl.hpp"
#    include "acclib/fields/tasks/FieldTaskBuilder_impl.hpp"
#    include "acclib/particles/tasks/ParticleTaskMaker_impl.hpp"
#endif
