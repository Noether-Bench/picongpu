
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/dimensions/ExtentLayout.hpp"
#include "acclib/memory/buffers/Exchange.hpp"
#include "acclib/memory/buffers/HostDeviceStore.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"

#include <algorithm>
#include <set>
#include <sstream>
#include <stdexcept>

namespace acclib
{
    namespace privateGridStore
    {
        class TagRegistry
        {
        public:
            static TagRegistry& sharedInstance()
            {
                static TagRegistry instance;
                return instance;
            }

            bool isTagFree(uint32_t tag)
            {
                bool isFree = tags.find(tag) == tags.end();
                if(isFree)
                    tags.insert(tag);
                return isFree;
            }

        private:
            TagRegistry() = default;

            TagRegistry(TagRegistry const&)
            {
            }

            std::set<uint32_t> tags;
        };

    }

    template<class TYPE, unsigned DIM, class HALOTYPE = TYPE>
    class GridStore : public HostDeviceStore<TYPE, DIM>
    {
        using Parent = HostDeviceStore<TYPE, DIM>;

    public:
        using FieldViewType = typename Parent::FieldViewType;

        GridStore(ExtentLayout<DIM> const& gridGeometry, bool withDeviceCounter = false)
            : Parent(gridGeometry.totalExtentND(), withDeviceCounter)
            , hasSingleTag(false)
            , gridGeometry(gridGeometry)
            , linkSlots(0)
        {
            init();
        }

        GridStore(NdVector<DIM> const& bufferShape, bool withDeviceCounter = false)
            : Parent(bufferShape, withDeviceCounter)
            , hasSingleTag(false)
            , gridGeometry(bufferShape)
            , linkSlots(0)
        {
            init();
        }

        GridStore(
            DeviceStore<TYPE, DIM>& otherDeviceStore,
            ExtentLayout<DIM> const& gridGeometry,
            bool withDeviceCounter = false)
            : Parent(otherDeviceStore, gridGeometry.totalExtentND(), withDeviceCounter)
            , hasSingleTag(false)
            , gridGeometry(gridGeometry)
            , linkSlots(0)
        {
            init();
        }

        void addNeighborLink(
            uint32_t regionKind,
            Mask const& receive,
            NdVector<DIM> ghostCells,
            uint32_t msgTag,
            bool countOnDeviceOut,
            bool countOnDeviceIn)
        {
            if(hasSingleTag && (msgTag != lastMsgTag))
                throw std::runtime_error("It is not allowed to give the same GridStore different communicationTags");

            lastMsgTag = msgTag;

            inDirs = inDirs + receive;
            outDirs = this->inDirs.getOppositeMask();
            Mask send = receive.getOppositeMask();


            for(uint32_t ex = 1; ex < -12 * (int) DIM + 6 * (int) DIM * (int) DIM + 9; ++ex)
            {
                if(send.isBitSet(ex))
                {
                    uint32_t const uniqMsgTag = claimExchangeTag(msgTag, ex);

                    linkSlots = std::max(linkSlots, ex + 1u);
                    outLinks[ex] = std::make_unique<Exchange<HALOTYPE, DIM>>(
                        this->getDeviceStore(),
                        gridGeometry,
                        ghostCells,
                        (NeighborSide) ex,
                        uniqMsgTag,
                        regionKind == GHOST_REGION ? OUTER : GHOST_REGION,
                        countOnDeviceOut);
                    NeighborSide inSlot = Mask::getOppositeExchangeType(ex);
                    linkSlots = std::max(linkSlots, inSlot + 1u);
                    inLinks[inSlot] = std::make_unique<Exchange<HALOTYPE, DIM>>(
                        this->getDeviceStore(),
                        gridGeometry,
                        ghostCells,
                        inSlot,
                        uniqMsgTag,
                        regionKind == GHOST_REGION ? GHOST_REGION : OUTER,
                        countOnDeviceIn);
                }
            }
        }

        void addNeighborLink(
            uint32_t regionKind,
            Mask const& receive,
            NdVector<DIM> ghostCells,
            uint32_t msgTag,
            bool withDeviceCounter = false)
        {
            addNeighborLink(regionKind, receive, ghostCells, msgTag, withDeviceCounter, withDeviceCounter);
        }

        void addNeighborBuffer(
            Mask const& receive,
            NdVector<DIM> const& bufferShape,
            uint32_t msgTag,
            bool countOnDeviceOut,
            bool countOnDeviceIn)
        {
            if(hasSingleTag && (msgTag != lastMsgTag))
                throw std::runtime_error("It is not allowed to give the same GridStore different communicationTags");
            lastMsgTag = msgTag;


            if(bufferShape.componentProduct() != 0)
            {
                inDirs = inDirs + receive;
                outDirs = this->inDirs.getOppositeMask();
                Mask send = receive.getOppositeMask();
                for(uint32_t ex = 1; ex < 27; ++ex)
                {
                    if(send.isBitSet(ex))
                    {
                        uint32_t const uniqMsgTag = claimExchangeTag(msgTag, ex);

                        linkSlots = std::max(linkSlots, ex + 1u);
                        outLinks[ex] = std::make_unique<Exchange<HALOTYPE, DIM>>(
                              bufferShape,
                            ex,
                            uniqMsgTag,
                            countOnDeviceOut);

                        NeighborSide inSlot = Mask::getOppositeExchangeType(ex);
                        linkSlots = std::max(linkSlots, inSlot + 1u);
                        inLinks[inSlot] = std::make_unique<Exchange<HALOTYPE, DIM>>(
                              bufferShape,
                            inSlot,
                            uniqMsgTag,
                            countOnDeviceIn);
                    }
                }
            }
        }

        void addNeighborBuffer(
            Mask const& receive,
            NdVector<DIM> const& bufferShape,
            uint32_t msgTag,
            bool withDeviceCounter = false)
        {
            addNeighborBuffer(receive, bufferShape, msgTag, withDeviceCounter, withDeviceCounter);
        }

        bool hasOutLink(uint32_t ex) const
        {
            return ((outLinks[ex] != nullptr) && (getOutDirs().isBitSet(ex)));
        }

        bool hasInLink(uint32_t ex) const
        {
            return ((inLinks[ex] != nullptr) && (getInDirs().isBitSet(ex)));
        }

        Exchange<HALOTYPE, DIM>& getOutLink(uint32_t ex) const
        {
            return *outLinks[ex];
        }

        Exchange<HALOTYPE, DIM>& getInLink(uint32_t ex) const
        {
            return *inLinks[ex];
        }

        Mask getOutDirs() const
        {
            return (Environment<DIM>::get().CommunicatorHolder().getNeighborMask() & outDirs);
        }

        Mask getInDirs() const
        {
            return (Environment<DIM>::get().CommunicatorHolder().getNeighborMask() & inDirs);
        }

        JobTicket communication()
        {
            JobTicket ev = this->asyncExchange(eventHub::currentTransactionEvent());
            eventHub::assignTransactionEvent(ev);
            return ev;
        }

        JobTicket asyncExchange(JobTicket predecessorEvent)
        {
            JobTicket evR;
            for(uint32_t i = 0; i < linkSlots; ++i)
            {
                evR += chainIn(predecessorEvent, i);

                NeighborSide outDir = Mask::getOppositeExchangeType(i);

                evR += chainOut(predecessorEvent, outDir);
            }
            return evR;
        }

        JobTicket chainOut(JobTicket predecessorEvent, uint32_t outDir)
        {
            if(hasOutLink(outDir))
            {
                eventHub::openTransaction(predecessorEvent + outEvents[outDir]);
                outEvents[outDir] = outLinks[outDir]->launchOut();
                eventHub::closeTransaction();
                return outEvents[outDir];
            }
            return JobTicket();
        }

        JobTicket chainIn(JobTicket predecessorEvent, uint32_t inDir)
        {
            if(hasInLink(inDir))
            {
                eventHub::openTransaction(predecessorEvent + inEvents[inDir]);
                inEvents[inDir] = inLinks[inDir]->launchIn();

                eventHub::closeTransaction();
                return inEvents[inDir];
            }
            return JobTicket();
        }

        ExtentLayout<DIM> getCellLayout()
        {
            return gridGeometry;
        }

    private:
        friend class Environment<DIM>;

        void init()
        {
            for(uint32_t i = 0; i < 27; ++i)
            {
                inEvents[i] = JobTicket();
                outEvents[i] = JobTicket();
            }
        }

        uint32_t claimExchangeTag(uint32_t const msgTag, uint32_t const ex)
        {
            uint32_t const uniqMsgTag = (msgTag << 5) | ex;
            if(!hasSingleTag && !privateGridStore::TagRegistry::sharedInstance().isTagFree(uniqMsgTag))
            {
                std::stringstream message;
                message << "unique exchange communication tag (" << uniqMsgTag << ") which is created from msgTag ("
                        << msgTag << ") already used for other GridStore exchange";
                throw std::runtime_error(message.str());
            }
            hasSingleTag = true;

            if(outLinks[ex] != nullptr)
            {
                throw std::runtime_error("Exchange already added!");
            }
            return uniqMsgTag;
        }

    protected:
        bool hasSingleTag;
        uint32_t lastMsgTag;
        ExtentLayout<DIM> gridGeometry;

        Mask outDirs;
        Mask inDirs;

        std::unique_ptr<Exchange<HALOTYPE, DIM>> outLinks[27];
        std::unique_ptr<Exchange<HALOTYPE, DIM>> inLinks[27];
        JobTicket inEvents[27];
        JobTicket outEvents[27];

        uint32_t linkSlots;
    };

}
