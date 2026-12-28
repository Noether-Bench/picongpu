
#pragma once

#include <iostream>
#include <stdexcept>
#include <string>

#include <mpi.h>

int const GridRootRank = 0;

enum
{
    gridStartupTag = 1,
    gridNodeNameTag = 2,
    gridNodeRankTag = 3,
    gridShutdownTag = 4,
    exchangeTagBase = 5
};

#define REQUIRE_MPI_SUCCESS(cmd)                                                                                                \
    {                                                                                                                 \
        int error = cmd;                                                                                              \
        if(error != MPI_SUCCESS)                                                                                      \
        {                                                                                                             \
            std::cerr << "<" << __FILE__ << ">:" << __LINE__;                                                         \
            throw std::runtime_error(std::string("[MPI] Error"));                                                     \
        }                                                                                                             \
    }

#define REQUIRE_MPI_SUCCESS_NO_EXCEPT(cmd)                                                                                      \
    {                                                                                                                 \
        int error = cmd;                                                                                              \
        if(error != MPI_SUCCESS)                                                                                      \
        {                                                                                                             \
            std::cerr << "[MPI] Error code " << error << " in <" << __FILE__ << ">:" << __LINE__;                     \
        }                                                                                                             \
    }
