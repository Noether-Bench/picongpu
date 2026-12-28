
#pragma once

#include "acclib/mpi/GetMPI_ReductionOperator.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace math
    {
        namespace operation
        {
            struct Mul
            {
                template<typename Dst, typename Src>
                HOST_DEVICE_INLINE constexpr void operator()(Dst& dst, Src const& src) const
                {
                    dst *= src;
                }

                template<typename Dst, typename Src, typename T_Executor>
                HOST_DEVICE_INLINE constexpr void operator()(T_Executor const&, Dst& dst, Src const& src) const
                {
                    dst *= src;
                }
            };
        }
    }
}

namespace acclib
{
    namespace mpi
    {
        template<>
        HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::Mul>()
        {
            return MPI_PROD;
        }
    }
}
