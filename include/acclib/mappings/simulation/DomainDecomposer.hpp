
#pragma once

#include "acclib/communication/CartesianCommunicator.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/eventHub.hpp"
#include "acclib/mappings/simulation/CommunicatorHolder.hpp"
#include "acclib/mappings/simulation/GridPartition.hpp"

namespace acclib
{
    template<unsigned DIM>
    class DomainDecomposer
    {
    public:
        void init(NdVector<DIM> nodes, NdVector<DIM> periodicFlags = NdVector<DIM>())
        {
            static bool commReady = false;
            if(!commReady)
            {
                deviceCounts = nodes;

                NdVector<AXES3> tmp;
                NdVector<AXES3> periodicScratch;
                tmp[0] = nodes[0];
                periodicScratch[0] = periodicFlags[0];
                if constexpr(DIM < AXES2)
                {
                    tmp[1] = 1;
                    periodicScratch[1] = 1;
                }
                else
                {
                    tmp[1] = nodes[1];
                    periodicScratch[1] = periodicFlags[1];
                }

                if constexpr(DIM < AXES3)
                {
                    tmp[2] = 1;
                    periodicScratch[2] = 1;
                }
                else
                {
                    tmp[2] = nodes[2];
                    periodicScratch[2] = periodicFlags[2];
                }

                comm.init(tmp, periodicScratch);
                commReady = true;

                Environment<DIM>::get().CommunicatorHolder().setCommLink(comm);
            }
        }

        NdVector<DIM> const getDeviceCounts() const
        {
            return deviceCounts;
        }

        NdVector<DIM> const getRankCoord() const
        {
            return comm.getGridPosition();
        }

        uint32_t getLinearRank() const
        {
            return math::linearize(getDeviceCounts(), getRankCoord());
        }

        uint32_t getNodeLocalRank() const
        {
            return comm.getNodeLocalRank();
        }

        uint32_t getRankInWorld() const
        {
            return comm.getMpiRank();
        }

        uint32_t getWorldSize() const
        {
            return comm.getSize();
        }

        bool performSlide()
        {
            eventHub::drainAllTasks();

            bool result = comm.performSlide();

            refreshDomainOrigin();

            return result;
        }

        bool applySlides(size_t slideCount)
        {
            if(slideCount == 0)
                return false;

            bool result = comm.applySlides(slideCount);
            refreshDomainOrigin(slideCount);
            return result;
        }

        Mask const& getNeighborMask() const
        {
            return Environment<DIM>::get().CommunicatorHolder().getNeighborMask();
        }

        CartesianCommunicator<DIM>& getCommLink()
        {
            return comm;
        }

    private:
        friend class Environment<DIM>;

        DomainDecomposer() : deviceCounts(NdVector<DIM>())
        {
        }

        DomainDecomposer(DomainDecomposer const& gc)
        {
        }

        void refreshDomainOrigin(size_t slideCount = 1)
        {
            int rankCoordY = this->getRankCoord().y();
            GridPartition<DIM> const& gridPartition = Environment<DIM>::get().GridPartition();
            NdVector<DIM> subDomainOrigin(gridPartition.getLocalRegion().offset);
            NdVector<DIM> worldOffset(gridPartition.getGlobalRegion().offset);
            subDomainOrigin.y() = rankCoordY * gridPartition.getLocalRegion().size.y();
            worldOffset.y() += slideCount * gridPartition.getLocalRegion().size.y();

            Environment<DIM>::get().GridPartition().setLocalRegionOffset(subDomainOrigin);
            Environment<DIM>::get().GridPartition().setGlobalRegionOffset(worldOffset);
        }

        static DomainDecomposer<DIM>& sharedInstance()
        {
            static DomainDecomposer<DIM> instance;
            return instance;
        }

        static CartesianCommunicator<DIM> comm;

        NdVector<DIM> deviceCounts;
    };

    template<unsigned DIM>
    CartesianCommunicator<DIM> DomainDecomposer<DIM>::comm;

}
