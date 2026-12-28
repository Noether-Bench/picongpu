
#pragma once

#include "acclib/dimensions/ExtentLayout.hpp"
#include "acclib/workerTeam/LockstepBlockSpec.hpp"
#include "acclib/math/Vector.hpp"
#include "acclib/memory/buffers/GridStore.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/meta/RangePair.hpp"
#include "acclib/meta/conversion/ListOfTypes.hpp"
#include "acclib/particles/Identifier.hpp"
#include "acclib/particles/SpeciesDescription.hpp"
#include "acclib/particles/boostAdapters/BaseChainGenerators.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/particles/views/StoreView.hpp"
#include "acclib/particles/memory/buffers/ExchangeStackView.hpp"
#include "acclib/particles/memory/dataRecords/PageLinkRecords.hpp"
#include "acclib/particles/memory/dataRecords/FixedSlotArray.hpp"
#include "acclib/particles/memory/dataRecords/TileCell.hpp"
#include "acclib/particles/memory/frames/ParticleBatch.hpp"
#include "acclib/traits/GetTypeSerial.hpp"

#include <memory>

namespace acclib
{
    namespace detail
    {
        template<uint32_t T_size>
        struct SlotPairMaker
        {
            template<typename X>
            struct apply
            {
                using type = meta::RangePair<
                    X,
                    FixedSlotArray<typename traits::AliasUnwrap<X>::type::type, std::integral_constant<uint32_t, T_size>>>;
            };
        };
    }

    template<typename T_ParticleLayout, typename T_TileSize, typename T_MemPool, unsigned DIM>
    class ParticleStore
    {
    public:
        using BorderPageIndex = ExchangeSpanRecord<exchangeIndex_t, DIM - 1>;

        using TileCellSize = T_TileSize;

        using ParticleFieldTypes = MakeList_t<typename T_ParticleLayout::AttributeTypeList, cellInTile, multiplicityTag>;

        using BorderAttributeSeq = MakeList_t<typename T_ParticleLayout::AttributeTypeList, cellInTile>;

        using PageDescriptionWithManagementAttributes =
            typename ReplaceAttributeTypeList<T_ParticleLayout, ParticleFieldTypes>::type;

        using PageLinkPointers = MakeList_t<PreviousPagePtr<>, NextPagePtr<>>;

        using PageDescription =
            typename ReplacePageExtensionList<PageDescriptionWithManagementAttributes, PageLinkPointers>::type;

        using PageType
            = ParticleBatch<detail::SlotPairMaker<T_ParticleLayout::SlotCount::value>, PageDescription>;

        using PageDescriptionBorder =
            typename ReplaceAttributeTypeList<T_ParticleLayout, BorderAttributeSeq>::type;

        using PageTypeBorder = ParticleBatch<detail::SlotPairMaker<1U>, PageDescriptionBorder>;

        using TileCellType = TileCell<PageType, TileCellSize>;

        using DeviceMemoryPool = T_MemPool;
        using ParticleSpeciesBoxType = ParticleStoreView<PageType, typename DeviceMemoryPool::AllocatorHandle, TileCellSize, DIM>;

    private:
        enum
        {
            BorderElemByteCount = (sizeof(PageTypeBorder) + sizeof(BorderPageIndex))
        };

        using BorderIndexStore = GridStore<BorderPageIndex, AXES1>;
        using TileCellStore = GridStore<TileCellType, DIM>;
        using PageExchangeStore = GridStore<PageType, AXES1, PageTypeBorder>;

    public:
        ParticleStore(
            std::shared_ptr<DeviceMemoryPool> const& memPool,
            NdVector<DIM> layout,
            NdVector<DIM> tileCellSize)
            : tileCellSize(tileCellSize)
            , gridSize(layout)
            , m_sharedHeap(memPool)
            , borderIndexGridTag(traits::getSimDataId<uint32_t>())
        {
            borderIndexGrid = std::make_unique<BorderIndexStore>(NdVector<AXES1>(0));
            pagesExchanges = std::make_unique<PageExchangeStore>(NdVector<AXES1>(0));

            NdVector<DIM> tileCellCount = gridSize / tileCellSize;

            tileCells = std::make_unique<TileCellStore>(tileCellCount);

            reset();
        }

        void reset()
        {
            tileCells->getDeviceStore().setValue(TileCellType());
            tileCells->getHostStore().setValue(TileCellType());
        }

        void addNeighborLink(Mask receive, size_t usedBytes, uint32_t msgTag)
        {
            size_t numBorderPages = usedBytes / BorderElemByteCount;

            pagesExchanges
                ->addNeighborBuffer(receive, NdVector<AXES1>(numBorderPages), msgTag, true, false);

            borderIndexGrid->addNeighborBuffer(
                receive,
                NdVector<AXES1>(numBorderPages),
                borderIndexGridTag,
                true,
                false);
        }

        ParticleSpeciesBoxType getDeviceStoreView()
        {
            return ParticleSpeciesBoxType(tileCells->getDeviceStore().getAccessor(), m_sharedHeap->getAllocatorHandle());
        }

        ParticleSpeciesBoxType getHostStoreView(int64_t heapOffset)
        {
            return ParticleSpeciesBoxType(
                tileCells->getHostStore().getAccessor(),
                m_sharedHeap->getAllocatorHandle(),
                heapOffset);
        }

        bool hasOutLink(uint32_t ex)
        {
            return pagesExchanges->hasOutLink(ex);
        }

        bool hasInLink(uint32_t ex)
        {
            return pagesExchanges->hasInLink(ex);
        }

        ExchangeStackView<PageTypeBorder, BorderPageIndex, DIM - 1> getOutgoingStack(uint32_t ex)
        {
            return ExchangeStackView<PageTypeBorder, BorderPageIndex, DIM - 1>(
                pagesExchanges->getOutLink(ex),
                borderIndexGrid->getOutLink(ex));
        }

        ExchangeStackView<PageTypeBorder, BorderPageIndex, DIM - 1> getIncomingStack(uint32_t ex)
        {
            return ExchangeStackView<PageTypeBorder, BorderPageIndex, DIM - 1>(
                pagesExchanges->getInLink(ex),
                borderIndexGrid->getInLink(ex));
        }

        JobTicket asyncExchange(JobTicket predecessorEvent)
        {
            return pagesExchanges->asyncExchange(predecessorEvent)
                   + borderIndexGrid->asyncExchange(predecessorEvent);
        }

        JobTicket asyncSendBorderPages(JobTicket predecessorEvent, uint32_t ex)
        {
            JobTicket pagesExchangesEvent;
            JobTicket borderIndexGridEvent;
            JobTicket combinedSendEvent
                = pagesExchanges->chainOut(predecessorEvent, ex) + borderIndexGrid->chainOut(predecessorEvent, ex);

            return combinedSendEvent;
        }

        JobTicket asyncRecvBorderPages(JobTicket predecessorEvent, uint32_t ex)
        {
            return pagesExchanges->chainIn(predecessorEvent, ex)
                   + borderIndexGrid->chainIn(predecessorEvent, ex);
        }

        NdVector<DIM> getTileCellsCount()
        {
            ACCLIB_ASSERT(tileCells != nullptr);
            return tileCells->getCellLayout().totalExtentND();
        }

        ExtentLayout<DIM> getTileCellsLayout()
        {
            ACCLIB_ASSERT(tileCells != nullptr);
            return tileCells->getCellLayout();
        }

        NdVector<DIM> getTileCellSize()
        {
            return tileCellSize;
        }

        void downloadToHost()
        {
            tileCells->downloadToHost();
        }


    private:
        std::unique_ptr<BorderIndexStore> borderIndexGrid;

        std::unique_ptr<TileCellStore> tileCells;
        std::unique_ptr<PageExchangeStore> pagesExchanges;

        NdVector<DIM> tileCellSize;
        NdVector<DIM> gridSize;
        std::shared_ptr<DeviceMemoryPool> m_sharedHeap;
        uint32_t borderIndexGridTag;
    };

    namespace workerTeam::traits
    {
        template<typename T_ParticleLayout, typename T_TileSize, typename T_MemPool, unsigned T_spaceDim>
        struct DeriveBlockConfig<ParticleStore<T_ParticleLayout, T_TileSize, T_MemPool, T_spaceDim>>
            : std::true_type
        {
            static constexpr uint32_t pageCapacity
                = ParticleStore<T_ParticleLayout, T_TileSize, T_MemPool, T_spaceDim>::PageType::pageCapacity;
            using type = LockstepBlockSpec<math::CT::UInt32<pageCapacity>>;
        };
    }

}
