
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/assert.hpp"
#include "acclib/communication/comm_shared_defs.hpp"
#include "acclib/mpi/GetMPI_ReductionOperator.hpp"
#include "acclib/mpi/MpiStructDescriptor.hpp"
#include "acclib/mpi/reductionStrategies/ReduceToAll.hpp"
#include "acclib/types.hpp"

#include <mpi.h>

namespace acclib
{
    namespace mpi
    {
        struct MPISubgroupReducer
        {
            MPISubgroupReducer() : comm(MPI_COMM_NULL)
            {
            }

            virtual ~MPISubgroupReducer()
            {
                if(isSubgroupCommReady)
                {
                    REQUIRE_MPI_SUCCESS_NO_EXCEPT(MPI_Comm_free(&comm));
                }
            }

            template<class ReduceStrategy>
            bool isResultReady(ReduceStrategy const& method)
            {
                if(!isSubgroupCommReady)
                    participate(true);
                return method.isResultReady(procIndex);
            }

            bool isResultReady()
            {
                if(!isSubgroupCommReady)
                    participate(true);
                return this->isResultReady(::acclib::mpi::reductionStrategies::ReduceToAll());
            }

            void participate(bool isActive)
            {
                if(isSubgroupCommReady)
                {
                    REQUIRE_MPI_SUCCESS(MPI_Comm_free(&comm));
                    procIndex = -1;
                    reduceGroupSize = 0;
                    isSubgroupCommReady = false;
                }

                int commSize;
                REQUIRE_MPI_SUCCESS(MPI_Comm_size(MPI_COMM_WORLD, &commSize));
                std::vector<int> participantRanks(commSize);
                std::vector<int> subgroupRanks(commSize);
                REQUIRE_MPI_SUCCESS(MPI_Comm_rank(MPI_COMM_WORLD, &procIndex));

                if(!isActive)
                    procIndex = -1;

                eventHub::currentTransactionEvent().awaitTaskDone();
                REQUIRE_MPI_SUCCESS(MPI_Allgather(&procIndex, 1, MPI_INT, &participantRanks[0], 1, MPI_INT, MPI_COMM_WORLD));

                for(int i = 0; i < commSize; ++i)
                {
                    if(participantRanks[i] != -1)
                    {
                        subgroupRanks[reduceGroupSize] = participantRanks[i];
                        reduceGroupSize++;
                    }
                }

                MPI_Group group = MPI_GROUP_NULL;
                MPI_Group newgroup = MPI_GROUP_NULL;
                REQUIRE_MPI_SUCCESS(MPI_Comm_group(MPI_COMM_WORLD, &group));
                REQUIRE_MPI_SUCCESS(MPI_Group_incl(group, reduceGroupSize, &subgroupRanks[0], &newgroup));

                REQUIRE_MPI_SUCCESS(MPI_Comm_create(MPI_COMM_WORLD, newgroup, &comm));

                if(procIndex != -1)
                {
                    REQUIRE_MPI_SUCCESS(MPI_Comm_rank(comm, &procIndex));
                    isSubgroupCommReady = true;
                }
                REQUIRE_MPI_SUCCESS(MPI_Group_free(&group));
                REQUIRE_MPI_SUCCESS(MPI_Group_free(&newgroup));
            }

            template<class Functor, typename Type, class ReductionStrategy>
            HOST_INLINE void operator()(Functor func, Type* dest, Type* src, size_t const n, ReductionStrategy const method)
            {
                if(!isSubgroupCommReady)
                    participate(true);
                using ValueType = Type;

                method(
                    func,
                    dest,
                    src,
                    n * ::acclib::mpi::getMPI_RepeatedDatatype<ValueType>().repeatCount,
                    ::acclib::mpi::getMPI_RepeatedDatatype<ValueType>().dataType,
                    ::acclib::mpi::getMpiReduceOp<Functor>(),
                    comm);
            }

            template<class Functor, typename Type>
            HOST_INLINE void operator()(Functor func, Type* dest, Type* src, size_t const n)
            {
                if(!isSubgroupCommReady)
                    participate(true);
                this->operator()(func, dest, src, n, ::acclib::mpi::reductionStrategies::ReduceToAll());
            }


        private:
            MPI_Comm comm;
            int procIndex{-1};
            int reduceGroupSize{0};
            bool isSubgroupCommReady{false};
        };
    }
}
