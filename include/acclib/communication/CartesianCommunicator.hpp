
#pragma once

#include "acclib/communication/IRankCommunicator.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/types.hpp"

#include <utility>

#include <mpi.h>

namespace acclib
{
    template<unsigned DIM>
    class CartesianCommunicator : public IRankCommunicator
    {
    public:
        CartesianCommunicator() = default;

        virtual ~CartesianCommunicator() = default;

        int getMpiRank() override
        {
            return procIndex;
        }

        virtual int getSize()
        {
            return procCount;
        }

        MPI_Comm getCartComm() const
        {
            return cartComm;
        }

        MPI_Comm getSignalComm() const
        {
            return signalComm;
        }

        MPI_Info getInfoHandle() const
        {
            return MPI_INFO_NULL;
        }

        NdVector<AXES3> getPeriodicFlags() const override
        {
            return this->periodicFlags;
        }

        void init(NdVector<AXES3> processGridSize, NdVector<AXES3> periodicFlags);

        uint32_t getNodeLocalRank()
        {
            return nodeLocalRank;
        }


        Mask const& getNeighborMask() const override
        {
            return neighbourMask;
        }

        NdVector<DIM> const getGridPosition() const
        {
            return this->coordinates;
        }

        MPI_Request* launchOut(uint32_t ex, char const* outgoing_buffer, size_t outgoing_count, uint32_t tag) override;


        MPI_Request* launchIn(uint32_t ex, char* incoming_buffer, size_t incoming_capacity, uint32_t tag) override;


        bool performSlide() override;


        bool applySlides(size_t slideCount) override;

        int NeighborRankOf(uint32_t type)
        {
            return ranks[type];
        }


    protected:
        void recomputeNodeLocalRank();

        void recomputeCoordinates();

    private:
        NdVector<DIM> coordinates;

        NdVector<AXES3> periodicFlags;
        MPI_Comm cartComm;
        MPI_Comm signalComm;
        int ranks[27];
        int dims[3];
        Mask neighbourMask;
        int nodeLocalRank{0};
        int ycursor;

        int procIndex;
        int procCount;
    };

}
