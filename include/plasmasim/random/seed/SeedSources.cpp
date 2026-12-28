
#include "plasmasim/random/seed/SeedSources.hpp"

#include <chrono>
#include <cstdlib>
#include <string>

#include <mpi.h>

namespace plasmasim
{
    namespace random
    {
        namespace seed
        {
            uint32_t ClockSeedSource::operator()() const
            {
                auto now = std::chrono::system_clock::now();
                uint32_t epoch_milliseconds
                    = std::chrono::time_point_cast<std::chrono::milliseconds>(now).time_since_epoch().count();

                MPI_Bcast(&epoch_milliseconds, 1, MPI_UINT32_T, 0, MPI_COMM_WORLD);

                return epoch_milliseconds;
            }

            uint32_t EnvironmentSeedSource::operator()() const
            {
                char* seedText = nullptr;
                uint32_t seed = 0;
                seedText = std::getenv("CODE_SEED");
                if(seedText)
                    seed = std::stoi(seedText);

                return seed;
            }

        }
    }
}
