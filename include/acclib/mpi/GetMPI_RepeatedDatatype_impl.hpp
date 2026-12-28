
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace mpi
    {
        namespace def
        {
            template<>
            struct MpiStructDescriptor<int>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_INT, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<unsigned>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_UNSIGNED, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<long>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_LONG, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<unsigned long>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_UNSIGNED_LONG, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<long long>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_LONG_LONG, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<unsigned long long>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_UNSIGNED_LONG_LONG, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<float>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_FLOAT, 1};
                }
            };

            template<>
            struct MpiStructDescriptor<double>
            {
                MPI_RepeatedDatatype operator()() const
                {
                    return {MPI_DOUBLE, 1};
                }
            };

        }
    }

}
