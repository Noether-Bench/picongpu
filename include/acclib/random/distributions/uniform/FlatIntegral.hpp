
#pragma once

#include "acclib/random/distributions/Uniform.hpp"
#include "acclib/types.hpp"

#include <type_traits>

namespace acclib
{
    namespace random
    {
        namespace distributions
        {
            namespace detail
            {
                template<typename T_Item, class T_PrngMethod>
                class Uniform<
                    T_Item,
                    T_PrngMethod,
                    std::conditional_t<
                        std::is_integral_v<T_Item> && (sizeof(T_Item) <= 4 || sizeof(T_Item) == 8),
                        void,
                        T_Item>>
                {
                    using PrngMethod = T_PrngMethod;
                    using TaskPhaseType = typename PrngMethod::TaskPhaseType;

                    static constexpr bool wideWord = sizeof(T_Item) == 8;

                    template<typename T_Executor>
                    DEVICE_INLINE static auto drawWord(T_Executor const& worker, TaskPhaseType& state)
                    {
                        if constexpr(wideWord)
                            return PrngMethod().next64Bits(worker, state);
                        else
                            return PrngMethod().next32Bits(worker, state);
                    }

                public:
                    using result_type = T_Item;

                    template<typename T_Executor>
                    DEVICE_INLINE result_type operator()(T_Executor const& worker, TaskPhaseType& state)
                    {
                        return static_cast<result_type>(drawWord(worker, state));
                    }
                };

            }
        }
    }
}
