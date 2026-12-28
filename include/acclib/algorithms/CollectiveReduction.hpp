
#pragma once

#include "acclib/device/Reduce.hpp"
#include "acclib/mpi/MPISubgroupReducer.hpp"
#include "acclib/traits/ElementTypeOf.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace algorithms
    {
        class CollectiveReduction
        {
        public:
            CollectiveReduction(uint32_t const byte, uint32_t const sharedScratchBytes = 4 * 1024) : reduce(byte, sharedScratchBytes)
            {
            }

            void participate(bool isActive)
            {
                joinsReduction = isActive;
                cross_rank_reducer.participate(isActive);
            }

            template<class ReduceStrategy>
            bool isResultReady(ReduceStrategy const& method = ::acclib::mpi::reductionStrategies::ReduceToAll())
            {
                return cross_rank_reducer.isResultReady(method);
            }

            template<class Functor, typename Src>
            typename traits::ElementTypeOf<Src>::ValueType operator()(Functor func, Src src, uint32_t n)
            {
                return (*this)(func, src, n, ::acclib::mpi::reductionStrategies::ReduceToAll());
            }

            template<class Functor, typename Src, class ReduceStrategy>
            typename traits::ElementTypeOf<Src>::ValueType operator()(
                Functor func,
                Src src,
                uint32_t n,
                ReduceStrategy const& method)
            {
                using Type = typename traits::ElementTypeOf<Src>::ValueType;

                if(joinsReduction)
                {
                    Type localTallies = reduce(func, src, n);
                    Type mpiReducedValue;

                    cross_rank_reducer(func, &mpiReducedValue, &localTallies, 1, method);
                    return mpiReducedValue;
                }
                return Type{};
            }


        private:
            bool joinsReduction = false;
            ::acclib::device::Reduce reduce;
            ::acclib::mpi::MPISubgroupReducer cross_rank_reducer;
        };
    }
}
