
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/assert.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/boxes/PitchedAccessor.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<class T_Item, unsigned T_spaceDim>
    class Buffer
    {
    protected:
        using ActiveCountHost = ::alpaka::Buf<CpuDevice, size_t, DimensionTag<AXES1>, BufferIndexType>;
        ActiveCountHost activeCountHost;
        MemSpace<T_spaceDim> m_maxExtentND;

    private:
        Buffer(Buffer const&) = delete;
        Buffer& operator=(Buffer const&) = delete;

    public:
        using FieldViewType = DataAccessor<PitchedAccessor<T_Item, T_spaceDim>>;

        Buffer(MemSpace<T_spaceDim> size)
            : activeCountHost(
                  alpaka::allocMappedBufIfSupported<size_t, BufferIndexType>(
                      manager::Device<CpuDevice>::get().current(),
                      manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                      MemSpace<AXES1>(1).toMemoryIndexVec()))
            , m_maxExtentND(size)
            , isPackedMemory(true)
        {
            Buffer::applySize(size.componentProduct());
        }

        virtual ~Buffer()
        {
            eventHub::beginOperation(IJob::TASK_CPU);
        }

        NdVector<T_spaceDim> maxExtentND() const
        {
            return m_maxExtentND;
        }

        virtual T_Item* data() = 0;

        virtual size_t size()
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            return alpaka::getPtrNative(this->activeCountHost)[0];
        }

        virtual void applySize(size_t const newSize)
        {
            eventHub::beginOperation(IJob::TASK_CPU);
            ACCLIB_ASSERT(static_cast<size_t>(newSize) <= static_cast<size_t>(maxExtentND().componentProduct()));
            alpaka::getPtrNative(this->activeCountHost)[0] = newSize;
        }

        virtual MemSpace<T_spaceDim> totalExtentND()
        {
            return totalExtentND(size());
        }

        virtual MemSpace<T_spaceDim> totalExtentND(size_t size)
        {
            MemSpace<T_spaceDim> tmp;
            auto liveSize = size;


            if constexpr(T_spaceDim == AXES1)
            {
                tmp[0] = liveSize;
            }
            if constexpr(T_spaceDim == AXES2)
            {
                if(liveSize <= m_maxExtentND[0])
                {
                    tmp[0] = liveSize;
                    tmp[1] = 1u;
                }
                else
                {
                    tmp[0] = m_maxExtentND[0];
                    tmp[1] = (liveSize + m_maxExtentND[0] - 1u) / m_maxExtentND[0];
                }
            }
            if constexpr(T_spaceDim == AXES3)
            {
                if(liveSize <= m_maxExtentND[0])
                {
                    tmp[0] = liveSize;
                    tmp[1] = 1u;
                    tmp[2] = 1u;
                }
                else if(liveSize <= (m_maxExtentND[0] * m_maxExtentND[1]))
                {
                    tmp[0] = m_maxExtentND[0];
                    tmp[1] = (liveSize + m_maxExtentND[0] - 1u) / m_maxExtentND[0];
                    tmp[2] = 1u;
                }
                else
                {
                    tmp[0] = m_maxExtentND[0];
                    tmp[1] = m_maxExtentND[1];
                    tmp[2] = (liveSize + (m_maxExtentND[0] * m_maxExtentND[1]) - 1u)
                             / (m_maxExtentND[0] * m_maxExtentND[1]);
                }
            }

            return tmp;
        }

        virtual void reset(bool keepData = false) = 0;

        virtual void setValue(T_Item const& value) = 0;

        virtual DataAccessor<PitchedAccessor<T_Item, T_spaceDim>> getAccessor() = 0;

        inline bool isPacked()
        {
            return isPackedMemory;
        }

        struct RawSpan
        {
            T_Item* ptr;
            size_t size;

            size_t sizeInBytes() const
            {
                return size * sizeof(T_Item);
            }

            char* asBytePtr() const
            {
                return reinterpret_cast<char*>(ptr);
            }
        };

        virtual RawSpan getCPtrAllocated() = 0;

        virtual RawSpan getCPtrActiveCount() = 0;

    protected:
        bool isPackedMemory = true;
    };

}
