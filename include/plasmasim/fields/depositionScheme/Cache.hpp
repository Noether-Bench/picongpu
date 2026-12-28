
#pragma once

#include "plasmasim/algorithms/Set.hpp"
#include "plasmasim/defines.hpp"

#include <acclib/mappings/threads/LockstepCellLoop.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>
#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        namespace detail
        {
            template<typename T_DepositPolicy, typename T_EnableCheck = void>
            struct Cache;

            template<typename T_DepositPolicy>
            struct Cache<T_DepositPolicy, typename std::enable_if<T_DepositPolicy::usesBlockStaging>::type>
            {
                template<typename T_CacheBlockLayout, typename T_Executor, typename T_CellBox>
                DEVICE_INLINE static auto create(T_Executor const& worker, T_CellBox const& gridFieldBox)
#if (!ALPAKA_COMP_CLANG)
                    -> decltype(acclib::CachedAccessor::create<0u, typename T_CellBox::ValueType>(
                        worker,
                        std::declval<T_CacheBlockLayout>()))
#endif
                {
                    auto cache = CachedAccessor::create<0u, typename T_CellBox::ValueType>(worker, T_CacheBlockLayout{});
                    clear<T_CacheBlockLayout>(worker, cache);
                    return cache;
                }

                template<typename T_CacheBlockLayout, typename T_Executor, typename T_BlockFieldBuffer, typename T_CellBox>
                DEVICE_INLINE static void flush(T_Executor const& worker, T_BlockFieldBuffer const& sharedFieldBox, T_CellBox gridFieldBox)
                {
                    typename T_DepositPolicy::GridCombineOp const op;
                    forEachBlockCell<T_CacheBlockLayout>(worker, op, gridFieldBox, sharedFieldBox);
                }

            private:
                //! sets every cell of the block buffer to zero
                template<typename T_CacheBlockLayout, typename T_Executor, typename T_BlockFieldBuffer>
                DEVICE_INLINE static void clear(T_Executor const& worker, T_BlockFieldBuffer& blockFieldBuffer)
                {
                    using ValueType = typename T_BlockFieldBuffer::ValueType;
                    Set<ValueType> set(ValueType::create(0.0_X));
                    forEachBlockCell<T_CacheBlockLayout>(worker, set, blockFieldBuffer);
                }

                //! applies the functor to every cell of the block layout, all workers of the block cooperating
                template<typename T_CacheBlockLayout, typename T_Executor, typename T_CellOp, typename... T_Boxes>
                DEVICE_INLINE static void forEachBlockCell(T_Executor const& worker, T_CellOp const& cellOp, T_Boxes&&... boxes)
                {
                    auto cellLoop = makeLockstepCellLoop<T_CacheBlockLayout>();
                    cellLoop(worker, cellOp, std::forward<T_Boxes>(boxes)...);
                }
            };

            template<typename T_DepositPolicy>
            struct Cache<T_DepositPolicy, typename std::enable_if<!T_DepositPolicy::usesBlockStaging>::type>
            {
                template<typename T_CacheBlockLayout, typename T_Executor, typename T_CellBox>
                DEVICE_INLINE static auto create([[maybe_unused]] T_Executor const& worker, T_CellBox const& gridFieldBox)
#if (!ALPAKA_COMP_CLANG)
                    -> T_CellBox
#endif
                {
                    return gridFieldBox;
                }

                template<typename T_CacheBlockLayout, typename T_Executor, typename T_BlockFieldBuffer, typename T_CellBox>
                DEVICE_INLINE static void flush(
                    T_Executor const&  ,
                    T_BlockFieldBuffer const&  ,
                    T_CellBox  )
                {
                }
            };
        }
    }
}
