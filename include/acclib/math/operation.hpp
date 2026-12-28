
#pragma once

#include "acclib/math/operation/Additive.hpp"
#include "acclib/math/operation/Assign.hpp"
#include "acclib/math/operation/Extrema.hpp"
#include "acclib/math/operation/Mul.hpp"
#include "acclib/math/operation/traits.hpp"
#include "acclib/mpi/GetMPI_ReductionOperator.hpp"
#include "acclib/types.hpp"

#include <cstdint>

namespace acclib::math::operation
{
    struct And
    {
        HOST_DEVICE_INLINE constexpr void operator()(uint32_t& destination, uint32_t const& source) const
        {
            destination = static_cast<uint32_t>(static_cast<bool>(destination) && static_cast<bool>(source));
        }

        template<typename T_Executor>
        HOST_DEVICE_INLINE constexpr void operator()(T_Executor const&, uint32_t& destination, uint32_t const& source) const
        {
            destination = static_cast<uint32_t>(static_cast<bool>(destination) && static_cast<bool>(source));
        }
    };
}

namespace acclib::mpi
{
    template<>
    HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::And>()
    {
        return MPI_LAND;
    }
}

namespace acclib::math::operation
{
    struct Or
    {
        HOST_DEVICE_INLINE constexpr void operator()(uint32_t& destination, uint32_t const& source) const
        {
            destination = static_cast<uint32_t>(static_cast<bool>(destination) || static_cast<bool>(source));
        }

        template<typename T_Executor>
        HOST_DEVICE_INLINE constexpr void operator()(T_Executor const&, uint32_t& destination, uint32_t const& source) const
        {
            destination = static_cast<uint32_t>(static_cast<bool>(destination) || static_cast<bool>(source));
        }
    };
}

namespace acclib::mpi
{
    template<>
    HOST_INLINE MPI_Op getMpiReduceOp<acclib::math::operation::Or>()
    {
        return MPI_LOR;
    }
}
