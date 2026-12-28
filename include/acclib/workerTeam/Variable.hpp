
#pragma once

#include "acclib/workerTeam/Config.hpp"
#include "acclib/workerTeam/Idx.hpp"
#include "acclib/memory/Array.hpp"
#include "acclib/types.hpp"

#include <type_traits>
#include <utility>

namespace acclib
{
    namespace workerTeam
    {
        template<typename T_Executor, typename T_Config>
        class IndexSweep;

        template<typename T_Item, typename T_Config>
        struct Variable
            : protected memory::Array<T_Item, T_Config::maxItemsPerWorker>
            , T_Config
        {
            using T_Config::itemCount;
            using T_Config::numWorkers;
            using T_Config::vectorWidth;

            using StorageArray = memory::Array<T_Item, T_Config::maxItemsPerWorker>;

            Variable() = default;

            template<typename... T_Args>
            HOST_DEVICE_INLINE explicit Variable(T_Args&&... args) : StorageArray(std::forward<T_Args>(args)...)
            {
            }

            HOST_DEVICE_INLINE Variable(Variable const&) = delete;

            HOST_DEVICE_INLINE Variable(Variable&&) = default;

            HOST_DEVICE_INLINE Variable& operator=(Variable&&) = default;

            HOST_DEVICE_INLINE typename StorageArray::const_reference operator[](Idx const idx) const
            {
                return StorageArray::operator[](idx.getWorkerItemPos());
            }

            HOST_DEVICE_INLINE typename StorageArray::reference operator[](Idx const idx)
            {
                return StorageArray::operator[](idx.getWorkerItemPos());
            }

        };

        template<typename T_Item, typename T_Executor, typename T_Config>
        HOST_DEVICE_INLINE auto makeWorkerVar(IndexSweep<T_Executor, T_Config> const& visitPtcls)
        {
            return Variable<T_Item, typename IndexSweep<T_Executor, T_Config>::BaseLayout>();
        }

        template<typename T_Item, typename T_Executor, typename T_Config, typename... T_Args>
        HOST_DEVICE_INLINE auto makeWorkerVar(IndexSweep<T_Executor, T_Config> const& visitPtcls, T_Args&&... args)
        {
            return Variable<T_Item, typename IndexSweep<T_Executor, T_Config>::BaseLayout>(std::forward<T_Args>(args)...);
        }

    }
}
