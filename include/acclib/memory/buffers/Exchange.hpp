
#pragma once

#include "acclib/assert.hpp"
#include "acclib/dimensions/ExtentLayout.hpp"
#include "acclib/eventHub/tasks/Factory.hpp"
#include "acclib/eventHub/tasks/ReceiveJob.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"
#include "acclib/memory/buffers/DeviceStore.hpp"
#include "acclib/memory/buffers/HostStore.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/types.hpp"

#include <memory>

namespace acclib
{
    template<class TYPE, unsigned DIM>
    class Exchange
    {
    public:
        using DeviceSideStore = DeviceStore<TYPE, DIM>;
        using HostSideStore = HostStore<TYPE, DIM>;

        Exchange(
            DeviceSideStore& source,
            ExtentLayout<DIM> bufferLayout,
            NdVector<DIM> ghostCells,
            uint32_t dirCode,
            uint32_t exchangeTag,
            uint32_t area = OUTER,
            bool withDeviceCounter = false)
            : hostBuffer(nullptr)
            , deviceStaging(nullptr)
            , exchange(dirCode)
            , msgTag(exchangeTag)
        {
            NdVector<DIM> tmp_size = bufferLayout.coreExtentND();

            NdVector<DIM> regionSpan = regionSpanFor(exchange);

            for(uint32_t dim = 0; dim < DIM; dim++)
            {
                if(DIM > dim && regionSpan[dim] == 1)
                    tmp_size[dim] = ghostCells[dim];
            }

            deviceBuffer = std::make_unique<DeviceSideStore>(
                source,
                tmp_size,
                regionOffsetFor(exchange, bufferLayout, ghostCells, area),
                withDeviceCounter);
            if constexpr(DIM > AXES1)
            {
                deviceStaging = std::make_unique<DeviceSideStore>(tmp_size, false);
            }

            if(!Environment<>::get().isDeviceDirectComm())
            {
                hostBuffer = std::make_unique<HostSideStore>(tmp_size);
            }
        }

        Exchange(NdVector<DIM> exchangeExtent, uint32_t dirCode, uint32_t exchangeTag, bool withDeviceCounter = false)
            : hostBuffer(nullptr)
            , deviceStaging(nullptr)
            , exchange(dirCode)
            , msgTag(exchangeTag)
        {
            deviceBuffer = std::make_unique<DeviceSideStore>(exchangeExtent, withDeviceCounter);

            if constexpr(DIM > AXES1)
            {
                deviceStaging = std::make_unique<DeviceSideStore>(exchangeExtent, false);
            }

            if(!Environment<>::get().isDeviceDirectComm())
            {
                hostBuffer = std::make_unique<HostSideStore>(exchangeExtent);
            }
        }

        NdVector<DIM> regionSpanFor(uint32_t exchange) const
        {
            NdVector<DIM> result;

            Mask activeAxes(exchange);

            if(activeAxes.includesExchange(NEG_X) || activeAxes.includesExchange(POS_X))
                result[0] = 1;

            if constexpr(DIM > AXES1)
                if(activeAxes.includesExchange(TOP) || activeAxes.includesExchange(Y_GROUP_START))
                    result[1] = 1;

            if constexpr(DIM > AXES2)
                if(activeAxes.includesExchange(X_GROUP_START) || activeAxes.includesExchange(Z_GROUP_START))
                    result[2] = 1;

            return result;
        }

        virtual ~Exchange() = default;

        NdVector<DIM> regionOffsetFor(
            uint32_t exchange,
            ExtentLayout<DIM>& bufferLayout,
            NdVector<DIM> ghostCells,
            uint32_t area) const
        {
            NdVector<DIM> size = bufferLayout.totalExtentND();
            NdVector<DIM> border = bufferLayout.guardExtentND();
            Mask mask(exchange);
            NdVector<DIM> scratch_offset;
            auto const offsetAlong = [&](uint32_t const d, auto const upperSide, auto const lowerSide)
            {
                if(mask.includesExchange(upperSide))
                {
                    scratch_offset[d] = size[d] - border[d] - ghostCells[d];
                    if(area == GHOST_REGION)
                    {
                        scratch_offset[d] += ghostCells[d];
                    }
                }
                else
                {
                    scratch_offset[d] = border[d];
                    if(area == GHOST_REGION && mask.includesExchange(lowerSide))
                    {
                        scratch_offset[d] -= ghostCells[d];
                    }
                }
            };
            if constexpr(DIM >= AXES1)
                offsetAlong(0u, POS_X, NEG_X);
            if constexpr(DIM >= AXES2)
                offsetAlong(1u, Y_GROUP_START, TOP);
            if constexpr(DIM == AXES3)
                offsetAlong(2u, Z_GROUP_START, X_GROUP_START);

            return scratch_offset;
        }

        HostSideStore& getHostStore()
        {
            ACCLIB_ASSERT(hostBuffer != nullptr);
            return *hostBuffer;
        }

        DeviceSideStore& getDeviceStore()
        {
            ACCLIB_ASSERT(deviceBuffer != nullptr);
            return *deviceBuffer;
        }

        bool hasDeviceStaging()
        {
            return deviceStaging != nullptr;
        }

        DeviceSideStore& getDeviceStaging()
        {
            ACCLIB_ASSERT(deviceStaging != nullptr);
            return *deviceStaging;
        }

        JobTicket launchOut()
        {
            return Environment<>::get().Factory().spawnSendJob(*this);
        }

        JobTicket launchIn()
        {
            return Environment<>::get().Factory().spawnReceiveJob(*this);
        }

        uint32_t getExchangeDirection() const
        {
            return exchange;
        }

        uint32_t getMsgTag() const
        {
            return msgTag;
        }

        typename Buffer<TYPE, DIM>::RawSpan getCPtrAllocated()
        {
            if(Environment<>::get().isDeviceDirectComm())
            {
                if(hasDeviceStaging())
                    return getDeviceStaging().getCPtrAllocated();
                else
                    return getDeviceStore().getCPtrAllocated();
            }

            return getHostStore().getCPtrAllocated();
        }

        typename Buffer<TYPE, DIM>::RawSpan getCPtrActiveCount()
        {
            if(Environment<>::get().isDeviceDirectComm())
            {
                if(hasDeviceStaging())
                    return getDeviceStaging().getCPtrActiveCount();
                else
                    return getDeviceStore().getCPtrActiveCount();
            }

            return getHostStore().getCPtrActiveCount();
        }

    protected:
        std::unique_ptr<HostSideStore> hostBuffer;

        std::unique_ptr<DeviceSideStore> deviceStaging;
        std::unique_ptr<DeviceSideStore> deviceBuffer;

        uint32_t exchange = std::numeric_limits<uint32_t>::max();
        uint32_t msgTag = std::numeric_limits<uint32_t>::max();
    };

}
