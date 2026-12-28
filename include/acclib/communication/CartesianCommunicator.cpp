
#include "acclib/communication/CartesianCommunicator.hpp"

#include "acclib/dimensions/Definition.hpp"

#include <array>

#include <mpi.h>

namespace acclib
{
    namespace detail
    {
        template<unsigned T_NUM_DIMS>
        struct RankCoordLogger;

        template<>
        struct RankCoordLogger<AXES1>
        {
            void operator()(int rank, int const (&coords)[AXES1]) const
            {
                log<libLog::MPI>("Rank: %1% ; coords %2%") % rank % coords[0];
            }
        };

        template<>
        struct RankCoordLogger<AXES2>
        {
            void operator()(int rank, int const (&coords)[AXES2]) const
            {
                log<libLog::MPI>("Rank: %1% ; coords %2% %3%") % rank % coords[0] % coords[1];
            }
        };

        template<>
        struct RankCoordLogger<AXES3>
        {
            void operator()(int rank, int const (&coords)[AXES3]) const
            {
                log<libLog::MPI>("Rank: %1% ; coords %2% %3% %4%") % rank % coords[0] % coords[1] % coords[2];
            }
        };

    }

    template<unsigned DIM>
    void CartesianCommunicator<DIM>::init(NdVector<AXES3> processGridSize, NdVector<AXES3> periodicFlags)
    {
        this->periodicFlags = periodicFlags;

        REQUIRE_MPI_SUCCESS(MPI_Comm_size(MPI_COMM_WORLD, &procCount));

        if(processGridSize.componentProduct() != procCount)
        {
            throw std::invalid_argument(
                "Wrong configuration of processes or wrong MPI launch call: MPI_COMM_WORLD has "
                + std::to_string(procCount) + " ranks, but process configuration " + std::to_string(processGridSize[0])
                + "x" + std::to_string(processGridSize[1]) + "x" + std::to_string(processGridSize[2])
                + " was requested");
        }

        MPI_Comm base_comm = MPI_COMM_WORLD;

        ycursor = 0;


        dims[0] = processGridSize.x();
        dims[1] = processGridSize.y();
        dims[2] = processGridSize.z();

        cartComm = MPI_COMM_NULL;

        int periods[] = {periodicFlags.x(), periodicFlags.y(), periodicFlags.z()};

        REQUIRE_MPI_SUCCESS(MPI_Cart_create(base_comm, DIM, dims, periods, 0, &cartComm));
        REQUIRE_MPI_SUCCESS(MPI_Comm_dup(cartComm, &signalComm));

        recomputeNodeLocalRank();

        recomputeCoordinates();
    }

    template<unsigned DIM>
    MPI_Request* CartesianCommunicator<DIM>::launchOut(
        uint32_t ex,
        char const* outgoing_buffer,
        size_t outgoing_count,
        uint32_t tag)
    {
        auto* request = new MPI_Request;

        REQUIRE_MPI_SUCCESS(MPI_Isend(
            (void*) outgoing_buffer,
            static_cast<int>(outgoing_count),
            MPI_CHAR,
            NeighborRankOf(ex),
            exchangeTagBase + tag,
            cartComm,
            request));

        return request;
    }


    template<unsigned DIM>
    MPI_Request* CartesianCommunicator<DIM>::launchIn(uint32_t ex, char* incoming_buffer, size_t incoming_capacity, uint32_t tag)
    {
        auto* request = new MPI_Request;

        REQUIRE_MPI_SUCCESS(MPI_Irecv(
            incoming_buffer,
            static_cast<int>(incoming_capacity),
            MPI_CHAR,
            NeighborRankOf(ex),
            exchangeTagBase + tag,
            cartComm,
            request));

        return request;
    }


    template<unsigned DIM>
    bool CartesianCommunicator<DIM>::performSlide()
    {
        if constexpr(DIM < AXES2)
            return false;

        ycursor--;
        if(ycursor == -dims[1])
            ycursor = 0;

        recomputeCoordinates();

        return coordinates[1] == dims[1] - 1;
    }

    template<unsigned DIM>
    bool CartesianCommunicator<DIM>::applySlides(size_t slideCount)
    {
        if(slideCount == 0)
            return false;

        if constexpr(DIM < AXES2)
            return false;

        bool result = false;

        for(size_t i = 0; i < (slideCount % dims[1]); ++i)
            result = performSlide();

        return result;
    }

    template<unsigned DIM>
    void CartesianCommunicator<DIM>::recomputeNodeLocalRank()
    {
        REQUIRE_MPI_SUCCESS(MPI_Comm_size(MPI_COMM_WORLD, &procCount));
        REQUIRE_MPI_SUCCESS(MPI_Comm_rank(MPI_COMM_WORLD, &procIndex));

        MPI_Comm nodeLocalComm;
        REQUIRE_MPI_SUCCESS(MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, procIndex, MPI_INFO_NULL, &nodeLocalComm));
        REQUIRE_MPI_SUCCESS(MPI_Comm_rank(nodeLocalComm, &nodeLocalRank));
        REQUIRE_MPI_SUCCESS(MPI_Comm_free(&nodeLocalComm));
    }

    template<unsigned DIM>
    void CartesianCommunicator<DIM>::recomputeCoordinates()
    {
        int coords[DIM];
        int rank;

        REQUIRE_MPI_SUCCESS(MPI_Comm_rank(cartComm, &rank));
        REQUIRE_MPI_SUCCESS(MPI_Cart_coords(cartComm, rank, DIM, coords));

        if(DIM >= AXES2)
        {
            if(dims[1] > 1)
                coords[1] = (coords[1] + ycursor) % dims[1];

            while(coords[1] < 0)
                coords[1] += dims[1];
        }

        detail::RankCoordLogger<DIM>()(rank, coords);

        for(uint32_t i = 0; i < DIM; ++i)
            this->coordinates[i] = coords[i];

        std::array<int, 3> neighborcoords;

        neighbourMask = Mask();

        for(int i = 1; i < -12 * (int) DIM + 6 * (int) DIM * (int) DIM + 9; i++)
        {
            for(uint32_t j = 0; j < DIM; j++)
                neighborcoords[j] = coords[j];

            Mask m(i);
            if(m.includesExchange(NEG_X))
                neighborcoords[0]--;
            if(m.includesExchange(POS_X))
                neighborcoords[0]++;

            if constexpr(DIM >= AXES2)
            {
                if(m.includesExchange(TOP))
                    neighborcoords[1]--;
                if(m.includesExchange(Y_GROUP_START))
                    neighborcoords[1]++;
            }

            if constexpr(DIM == AXES3)
            {
                if(m.includesExchange(Z_GROUP_START))
                    neighborcoords[2]++;
                if(m.includesExchange(X_GROUP_START))
                    neighborcoords[2]--;
            }

            bool ok = true;
            for(uint32_t j = 0; j < DIM; j++)
                if(periodicFlags[j] == 0
                   && (neighborcoords[j] < 0 || neighborcoords[j] >= dims[j]))
                    ok = false;

            if(ok)
            {
                if(dims[1] > 1)
                    neighborcoords[1] = (neighborcoords[1] - ycursor) % dims[1];

                REQUIRE_MPI_SUCCESS(MPI_Cart_rank(cartComm, neighborcoords.data(), &ranks[i]));
                neighbourMask = neighbourMask + Mask(i);
            }
            else
            {
                ranks[i] = -1;
            }

        }
    }

    template class CartesianCommunicator<AXES1>;
    template class CartesianCommunicator<AXES2>;
    template class CartesianCommunicator<AXES3>;
}
