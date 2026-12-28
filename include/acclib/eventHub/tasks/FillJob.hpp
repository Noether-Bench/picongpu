
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/tasks/DeviceJob.hpp"
#include "acclib/workerTeam.hpp"
#include "acclib/workerTeam/LockstepBlockSpec.hpp"
#include "acclib/mappings/simulation/CommunicatorHolder.hpp"
#include "acclib/memory/boxes/DataAccessor.hpp"
#include "acclib/memory/buffers/DeviceStore.hpp"

#include <type_traits>

namespace acclib
{
    namespace detail
    {
        template<typename T_Elem>
        struct PointerSource
        {
            T_Elem* ptr;
        };

        template<typename T_Item>
        constexpr bool isPointerSource = false;

        template<typename T_Elem>
        constexpr bool isPointerSource<PointerSource<T_Elem>> = true;
    }

    template<uint32_t T_chunkWidth>
    struct KernelFillRange
    {
        template<typename T_FieldView, typename T_Elem, typename T_ExtentVec, typename T_Backend, typename T_LockstepBlockSpec>
        DEVICE_INLINE void operator()(
            T_Backend const& acc,
            T_FieldView fillDataBox,
            T_Elem const& value,
            T_ExtentVec const& size,
            T_LockstepBlockSpec const& launchCfg) const
        {
            using ExtentVec = T_ExtentVec;

            ExtentVec const blockIndex(device::blockIndexOf(acc));
            ExtentVec blockSize(ExtentVec::create(1));
            blockSize.x() = T_chunkWidth;

            workerTeam::makeIndexSweep<T_chunkWidth>(launchCfg.acquireWorker(acc))(
                [&](uint32_t const linearIdx)
                {
                    auto virtualSlotIdx(ExtentVec::create(0));
                    virtualSlotIdx.x() = linearIdx;

                    ExtentVec const idx(blockSize * blockIndex + virtualSlotIdx);
                    if(idx.x() < size.x())
                    {
                        constexpr bool viaPointer = detail::isPointerSource<T_Elem>;
                        if constexpr(viaPointer)
                            fillDataBox(idx) = *value.ptr;
                        else
                            fillDataBox(idx) = value;
                    }
                });
        }
    };

    template<class TYPE, unsigned DIM>
    class DeviceStore;

    template<
        class T_Elem,
        unsigned T_spaceDim,
        bool T_isSmallTrivial
        = sizeof(T_Elem) <= 128 && std::is_trivially_copyable_v<T_Elem>>
    class FillJob;

    template<class T_Elem, unsigned T_spaceDim>
    class FillJobBase : public DeviceJob
    {
    public:
        using ValueType = T_Elem;
        static constexpr uint32_t dim = T_spaceDim;

        FillJobBase(DeviceStore<ValueType, dim>& dst, ValueType const& value)
            : DeviceJob()
            , destination(&dst)
            , value(value)
        {
        }

        ~FillJobBase() override
        {
            notify(this->jobId, STORE_VALUE, nullptr);
        }

        void init() override = 0;

        bool runStep() override
        {
            return hasCompleted();
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

    protected:
        std::string toString() override
        {
            return "FillJob";
        }

        DeviceStore<ValueType, dim>* destination;
        ValueType value;
    };

    template<class T_Elem, unsigned T_spaceDim>
    class FillJob<T_Elem, T_spaceDim, true> : public FillJobBase<T_Elem, T_spaceDim>
    {
    public:
        using ValueType = T_Elem;
        static constexpr uint32_t dim = T_spaceDim;

        FillJob(DeviceStore<ValueType, dim>& dst, ValueType const& value)
            : FillJobBase<ValueType, dim>(dst, value)
        {
        }

        ~FillJob() override = default;

        void init() override
        {
            size_t const liveSize = this->destination->size();
            MemSpace<dim> const regionExtentND(this->destination->totalExtentND(liveSize));

            if(regionExtentND.componentProduct() != 0)
            {
                auto gridSize = regionExtentND;

                constexpr uint32_t chunkWidth = 256;

                gridSize.x() = alpaka::core::divCeil(gridSize.x(), static_cast<size_t>(chunkWidth));
                auto launchCfg = workerTeam::makeBlockLayout<chunkWidth>();
                auto outBox = this->destination->getAccessor();
                auto blockSize = NdVector<dim>::create(1);
                blockSize.x() = launchCfg.numWorkers();

                auto one = NdVector<dim>::create(1);
                auto workDiv = alpaka::WorkDivMembers<DimensionTag<dim>, IdxType>{
                    gridSize.toKernelIndexVec(),
                    blockSize.toKernelIndexVec(),
                    one.toKernelIndexVec()};
                auto kernel = alpaka::createTaskKernel<Acc<dim>>(
                    workDiv,
                    KernelFillRange<chunkWidth>{},
                    outBox,
                    this->value,
                    regionExtentND,
                    launchCfg);
                auto queue = this->getBackendQueue();
                alpaka::enqueue(queue, kernel);
            }
            this->activate();
        }
    };

    template<class T_Elem, unsigned T_spaceDim>
    class FillJob<T_Elem, T_spaceDim, false> : public FillJobBase<T_Elem, T_spaceDim>
    {
    public:
        using ValueType = T_Elem;
        static constexpr uint32_t dim = T_spaceDim;

        using StagingBufType = ::alpaka::Buf<CpuDevice, T_Elem, DimensionTag<AXES1>, BufferIndexType>;

        FillJob(DeviceStore<ValueType, dim>& dst, ValueType const& value)
            : FillJobBase<ValueType, dim>(dst, value)
            , stagingBuf(
                  std::make_shared<StagingBufType>(alpaka::allocMappedBufIfSupported<ValueType, BufferIndexType>(
                      manager::Device<CpuDevice>::get().current(),
                      manager::Device<AcceleratorDevice>::get().getPlatformHandle(),
                      MemSpace<AXES1>(1).toMemoryIndexVec())))
        {
        }

        ~FillJob() override
        {
        }

        void init() override
        {
            size_t size = this->destination->size();
            MemSpace<dim> const regionExtentND(this->destination->totalExtentND(size));
            if(regionExtentND.componentProduct() != 0)
            {
                auto gridSize = regionExtentND;

                constexpr int chunkWidth = 256;

                gridSize.x() = ceil(static_cast<double>(gridSize.x()) / static_cast<double>(chunkWidth));

                auto headElemBuf = this->destination->asFlatViewPrefix(1);
                alpaka::getPtrNative(*stagingBuf)[0] = this->value;

                auto queue = this->getBackendQueue();
                alpaka::memcpy(queue, headElemBuf, *stagingBuf, MemSpace<AXES1>(1).toMemoryIndexVec());

                auto launchCfg = workerTeam::makeBlockLayout<chunkWidth>();
                auto outBox = this->destination->getAccessor();
                auto blockSize = NdVector<dim>::create(1);
                blockSize.x() = launchCfg.numWorkers();

                auto one = NdVector<dim>::create(1);
                auto workDiv = alpaka::WorkDivMembers<DimensionTag<dim>, IdxType>{
                    gridSize.toKernelIndexVec(),
                    blockSize.toKernelIndexVec(),
                    one.toKernelIndexVec()};
                auto kernel = alpaka::createTaskKernel<Acc<dim>>(
                    workDiv,
                    KernelFillRange<chunkWidth>{},
                    outBox,
                    detail::PointerSource<ValueType>{alpaka::getPtrNative(headElemBuf)},
                    regionExtentND,
                    launchCfg);
                alpaka::enqueue(queue, kernel);
            }

            this->activate();
        }

    private:
        std::shared_ptr<StagingBufType> stagingBuf;
    };

}
