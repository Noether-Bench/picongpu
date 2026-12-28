
#include "plasmasim/plugins/common/MpiBroadcastText.hpp"

#include <acclib/communication/comm_shared_defs.hpp>

#include <algorithm>
#include <fstream>
#include <numeric>
#include <sstream>
#include <vector>

namespace plasmasim
{
    std::string collective_file_read(std::string const& path, MPI_Comm comm)
    {
        int rank, size;
        REQUIRE_MPI_SUCCESS(MPI_Comm_rank(comm, &rank));
        REQUIRE_MPI_SUCCESS(MPI_Comm_size(comm, &size));

        std::string res;
        size_t textBytes = 0;
        if(rank == 0)
        {
            std::fstream handle;
            handle.open(path, std::ios_base::in);
            if(!handle.is_open())
            {
                throw std::runtime_error("Could not open JSON config file " + path + ".");
            }
            std::stringstream stream;
            stream << handle.rdbuf();
            res = stream.str();
            if(!handle.good())
            {
                throw std::runtime_error("Failed reading JSON config from file " + path + ".");
            }
            textBytes = res.size() + 1;
        }
        MPI_Datatype datatype = MPI_DatatypeOf<size_t>{}.value;
        int err = MPI_Bcast(&textBytes, 1, datatype, 0, comm);
        if(err != MPI_SUCCESS)
        {
            throw std::runtime_error("[collective_file_read] MPI_Bcast textBytes failure.");
        }
        std::vector<char> recvbuf(textBytes, 0);
        if(rank == 0)
        {
            std::copy_n(res.c_str(), textBytes, recvbuf.data());
        }
        err = MPI_Bcast(recvbuf.data(), textBytes, MPI_CHAR, 0, comm);
        if(err != MPI_SUCCESS)
        {
            throw std::runtime_error("[collective_file_read] MPI_Bcast file content failure.");
        }
        if(rank != 0)
        {
            res = recvbuf.data();
        }
        return res;
    }
}
