
#pragma once

#include "acclib/algorithms/math.hpp"
#include "acclib/math/operation/traits.hpp"
#include "acclib/mpi/GetMPI_ReductionOperator.hpp"
#include "acclib/types.hpp"

#include <limits>

namespace acclib
{
    namespace math
    {
        namespace operation
        {
            struct Max
            {
                template<typename Dst, typename Src>
                HOST_DEVICE_INLINE constexpr void operator()(Dst& dst, Src const& src) const
                {
                    dst = acclib::math::max(dst, src);
                }

                template<typename Dst, typename Src, typename T_Executor>
                HOST_DEVICE_INLINE constexpr void operator()(T_Executor const& worker, Dst& dst, Src const& src) const
                {
                    dst = alpaka::math::max(worker.getAccelerator(), dst, src);
                }
            };

            namespace traits
            {
                template<>
                struct AtomicOpTypeOf<Max>
                {
                    using type = alpaka::AtomicMax;
                };

                template<typename T_Value>
                struct IdentityElement<Max, T_Value>
                {
                    static constexpr T_Value value = []
                    {
                        using NumericBounds = std::numeric_limits<T_Value>;
                        if constexpr(NumericBounds::has_infinity)
                            return -NumericBounds::infinity();
                        else
                            return NumericBounds::lowest();
                    }();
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
        HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::Max>()
        {
            return MPI_MAX;
        }
    }
}

namespace acclib
{
    namespace math
    {
        namespace operation
        {
            struct Min
            {
                template<typename Dst, typename Src>
                HOST_DEVICE_INLINE constexpr void operator()(Dst& dst, Src const& src) const
                {
                    dst = acclib::math::min(dst, src);
                }

                template<typename Dst, typename Src, typename T_Executor>
                HOST_DEVICE_INLINE constexpr void operator()(T_Executor const& worker, Dst& dst, Src const& src) const
                {
                    dst = alpaka::math::min(worker.getAccelerator(), dst, src);
                }
            };

            namespace traits
            {
                template<>
                struct AtomicOpTypeOf<Min>
                {
                    using type = alpaka::AtomicMin;
                };

                template<typename T_Value>
                struct IdentityElement<Min, T_Value>
                {
                    static constexpr T_Value value = []
                    {
                        using NumericBounds = std::numeric_limits<T_Value>;
                        if constexpr(NumericBounds::has_infinity)
                            return NumericBounds::infinity();
                        else
                            return NumericBounds::max();
                    }();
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
        HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::Min>()
        {
            return MPI_MIN;
        }
    }
}
