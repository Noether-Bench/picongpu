
#pragma once

#include "acclib/math/operation/traits.hpp"
#include "acclib/mpi/GetMPI_ReductionOperator.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace math
    {
        namespace operation
        {
            struct Add
            {
                template<typename Dst, typename Src>
                HOST_DEVICE_INLINE constexpr void operator()(Dst& dst, Src const& src) const
                {
                    dst += src;
                }

                template<typename Dst, typename Src, typename T_Executor>
                HOST_DEVICE_INLINE constexpr void operator()(T_Executor const&, Dst& dst, Src const& src) const
                {
                    dst += src;
                }
            };

            namespace traits
            {
                template<>
                struct AtomicOpTypeOf<Add>
                {
                    using type = alpaka::AtomicAdd;
                };

                template<typename T_Value>
                struct IdentityElement<Add, T_Value>
                {
                    static constexpr T_Value value = T_Value(0);
                };

            }

        }
    }
}

namespace acclib
{
    namespace mpi
    {
        template<>
        HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::Add>()
        {
            return MPI_SUM;
        }
    }

    namespace math
    {
        namespace operation
        {
            struct Sub
            {
                template<typename Dst, typename Src>
                HOST_DEVICE_INLINE constexpr void operator()(Dst& dst, Src const& src) const
                {
                    dst -= src;
                }

                template<typename Dst, typename Src, typename T_Executor>
                HOST_DEVICE_INLINE constexpr void operator()(T_Executor const&, Dst& dst, Src const& src) const
                {
                    dst -= src;
                }
            };

            namespace traits
            {
                template<>
                struct AtomicOpTypeOf<Sub>
                {
                    using type = alpaka::AtomicSub;
                };
            }

        }
    }
}
