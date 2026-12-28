
#pragma once

#include "acclib/memory/buffers/DeviceStore.hpp"
#include "acclib/memory/buffers/HostStore.hpp"
#include "acclib/types.hpp"

#include <memory>
#include <type_traits>

namespace acclib
{
    template<typename T_Item, unsigned T_spaceDim>
    class HostDeviceStore
    {
        using HostStoreType = HostStore<T_Item, T_spaceDim>;
        using DeviceStoreType = DeviceStore<T_Item, T_spaceDim>;

    public:
        using ValueType = T_Item;
        using HostSideStore = HostStore<T_Item, T_spaceDim>;
        using DeviceSideStore = DeviceStore<T_Item, T_spaceDim>;
        using FieldViewType = typename HostStoreType::FieldViewType;
        ACCLIB_CASSERT_MSG(
            DataBoxTypes_must_agree,
            std::is_same_v<FieldViewType, typename DeviceStoreType::FieldViewType>);

        HostDeviceStore(NdVector<T_spaceDim> const& size, bool withDeviceCounter = false);

        HostDeviceStore(DeviceSideStore& otherDeviceStore, NdVector<T_spaceDim> const& size, bool withDeviceCounter = false);

        HOST_INLINE HostSideStore& getHostStore() const;

        HOST_INLINE DeviceSideStore& getDeviceStore() const;

        void reset(bool keepData = true);

        HOST_INLINE void copyHostToDevice();

        HOST_INLINE void downloadToHost();

    private:
        std::unique_ptr<HostSideStore> hostBuffer;
        std::unique_ptr<DeviceSideStore> deviceBuffer;
    };

    template<typename T_Item, unsigned T_spaceDim>
    HostDeviceStore<T_Item, T_spaceDim>::HostDeviceStore(NdVector<T_spaceDim> const& size, bool withDeviceCounter)
    {
        hostBuffer = std::make_unique<HostStore<T_Item, T_spaceDim>>(size);
        deviceBuffer = std::make_unique<DeviceStore<T_Item, T_spaceDim>>(size, withDeviceCounter);
    }

    template<typename T_Item, unsigned T_spaceDim>
    HostDeviceStore<T_Item, T_spaceDim>::HostDeviceStore(
        DeviceSideStore& otherDeviceStore,
        NdVector<T_spaceDim> const& size,
        bool withDeviceCounter)
    {
        hostBuffer = std::make_unique<HostStore<T_Item, T_spaceDim>>(size);
        deviceBuffer = std::make_unique<DeviceStoreType>(otherDeviceStore, size, NdVector<T_spaceDim>(), withDeviceCounter);
    }

    template<typename T_Item, unsigned T_spaceDim>
    HostStore<T_Item, T_spaceDim>& HostDeviceStore<T_Item, T_spaceDim>::getHostStore() const
    {
        return *hostBuffer;
    }

    template<typename T_Item, unsigned T_spaceDim>
    DeviceStore<T_Item, T_spaceDim>& HostDeviceStore<T_Item, T_spaceDim>::getDeviceStore() const
    {
        return *deviceBuffer;
    }

    template<typename T_Item, unsigned T_spaceDim>
    void HostDeviceStore<T_Item, T_spaceDim>::reset(bool keepData)
    {
        deviceBuffer->reset(keepData);
        hostBuffer->reset(keepData);
    }

    template<typename T_Item, unsigned T_spaceDim>
    void HostDeviceStore<T_Item, T_spaceDim>::copyHostToDevice()
    {
        deviceBuffer->uploadFrom(*hostBuffer);
    }

    template<typename T_Item, unsigned T_spaceDim>
    void HostDeviceStore<T_Item, T_spaceDim>::downloadToHost()
    {
        hostBuffer->uploadFrom(*deviceBuffer);
    }

}
