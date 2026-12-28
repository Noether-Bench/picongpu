
#if ENABLE_PARTICLE_MESH_DATA == 1

#    include "plasmasim/plugins/openPMD/Json.hpp"

#    include <openPMD/auxiliary/JSON.hpp>
#    include <openPMD/openPMD.hpp>


namespace plasmasim::openPMD
{
    auto mergeJsonConfig(std::string const& cliJsonInput, MPI_Comm comm) -> std::string
    {
        std::string const& baseJsonConfig = R"(
        {
          "hdf5": {
            "dataset": {
              "chunks": "none"
            }
          },
          "adios2": {
            "attribute_writing_ranks": 0,
            "engine": {
              "preferred_flush_target": "buffer",
              "parameters": {
                "BufferChunkSize": 2147381248
              }
            }
          }
        }
        )";
        return ::openPMD::json::merge(baseJsonConfig, cliJsonInput, comm);
    }

}

#endif
