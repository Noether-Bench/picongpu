
#pragma once

#include "acclib/eventHub/openGroups/EventGroupManager.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<uint32_t T_spaceDim = AXES1>
    class Environment;

    namespace detail
    {
        struct Environment;

        class RuntimeState
        {
            friend Environment;

            friend acclib::Environment<AXES1>;
            friend acclib::Environment<AXES2>;
            friend acclib::Environment<AXES3>;
            friend acclib::EventGroupManager;

            RuntimeState() = default;

            bool m_mpiReady{false};

            bool m_deviceChosen{false};

            bool m_layoutSet{false};

            bool m_deviceDirectComm{false};

            static RuntimeState& sharedInstance()
            {
                static RuntimeState instance;
                return instance;
            }

            bool isMpiReady()
            {
                return m_mpiReady;
            }

            bool isDeviceChosen()
            {
                return m_deviceChosen;
            }

            bool isLayoutSet()
            {
                return m_layoutSet;
            }

            HOST_INLINE void init();

            HOST_INLINE void finalize();

            HOST_INLINE void setDevice(int deviceOrdinal);

            void enableDeviceDirectComm()
            {
                m_deviceDirectComm = true;
            }

            bool isDeviceDirectComm() const
            {
                return m_deviceDirectComm;
            }
        };

    }
}
