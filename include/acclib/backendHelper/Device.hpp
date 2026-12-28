
#pragma once

#include "acclib/backendHelper/acc.hpp"

#include <alpaka/alpaka.hpp>

#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace acclib
{
    namespace manager
    {
        template<typename T_ManagedDevice>
        struct Device
        {
            using ManagedDevice = T_ManagedDevice;
            std::optional<ManagedDevice> m_device;

            int m_deviceIndex = -1;

            static Device& get()
            {
                static Device instance;
                return instance;
            }

            auto getPlatformHandle() const
            {
                return alpaka::Platform<ManagedDevice>{};
            }

            auto device(int idx = 0) -> ManagedDevice&
            {
                if(m_deviceIndex != -1)
                {
                    if(m_deviceIndex == idx)
                        return *m_device;
                    else
                        throw std::runtime_error(
                            std::string("Device with id '") + std::to_string(m_deviceIndex)
                            + "' is already selected, changing the device is not allowed.");
                }
                else
                {
                    int const numDevices = count();
                    if(idx >= numDevices)
                    {
                        std::stringstream err;
                        err << "Unable to return device " << idx << ". There are only " << numDevices << " devices!";
                        throw std::runtime_error(err.str());
                    }

                    std::optional<ManagedDevice> dev;

                    auto const platform = getPlatformHandle();
                    try
                    {
                        dev = std::make_optional<ManagedDevice>(alpaka::getDevByIdx(platform, idx));
                    }
                    catch(std::runtime_error const& e)
                    {
                        throw std::runtime_error(e.what());
                    }
                    m_device = std::move(dev);
                    m_deviceIndex = idx;
                    return *m_device;
                }
            }

            void reset()
            {
                if(!m_device)
                {
                    std::stringstream err;
                    err << "device " << m_deviceIndex << " can not destroyed (was never created) ";
                    throw std::runtime_error(err.str());
                }
                else
                {
                    m_deviceIndex = -1;
                    m_device.reset();
                }
            }

            auto id() -> int
            {
                return m_deviceIndex;
            }

            auto current() -> ManagedDevice&
            {
                assert(m_device.has_value());
                return *m_device;
            }

            auto count() -> int
            {
                auto const platform = alpaka::Platform<ManagedDevice>{};
                return static_cast<int>(::alpaka::getDevCount(platform));
            }

        protected:
            Device()
            {
            }
        };

    }
}
