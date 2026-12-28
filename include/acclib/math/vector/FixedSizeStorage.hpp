

#pragma once

#include "acclib/types.hpp"

#include <array>
#include <utility>

namespace acclib
{
    namespace math
    {
        template<typename T_Item, uint32_t T_spaceDim>
        struct FixedSizeStorage : private std::array<T_Item, T_spaceDim>
        {
            using BaseType = std::array<T_Item, T_spaceDim>;
            using BaseType::operator[];

            constexpr FixedSizeStorage() = default;

            template<typename... T_Args>
            requires(sizeof...(T_Args) == T_spaceDim)
            constexpr FixedSizeStorage(T_Args&&... args) : BaseType{std::forward<T_Args>(args)...}
            {
            }
        };
    }
}
