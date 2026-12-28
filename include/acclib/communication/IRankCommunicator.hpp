
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"
#include "acclib/types.hpp"

#include <mpi.h>

namespace acclib
{
    class IRankCommunicator
    {
    public:
        virtual Mask const& getNeighborMask() const = 0;

        virtual bool performSlide() = 0;

        virtual bool applySlides(size_t slideCount) = 0;


        virtual MPI_Request* launchOut(uint32_t ex, char const* outgoing_buffer, size_t outgoing_count, uint32_t tag) = 0;

        virtual MPI_Request* launchIn(uint32_t ex, char* incoming_buffer, size_t incoming_capacity, uint32_t tag) = 0;

        virtual int getMpiRank() = 0;

        virtual NdVector<AXES3> getPeriodicFlags() const = 0;
    };

}
