

#pragma once

#include "acclib/types.hpp"

#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace acclib
{
    namespace traits
    {
        template<typename T_SerialType = uint64_t>
        static T_SerialType getSimDataId();

        namespace detail
        {
            inline uint64_t& counter()
            {
                static uint64_t value = 0;
                return value;
            }

            template<typename T_Item>
            struct TypeSerialStore
            {
                static uint64_t const id;
            };

            template<typename T_Item>
            uint64_t const TypeSerialStore<T_Item>::id = getSimDataId<uint64_t>();

            template<typename T_SerialType>
            static void serialRangeCheck(uint64_t id)
            {
                constexpr uint64_t maxValue = std::numeric_limits<T_SerialType>::max();

                if(id > maxValue)
                {
                    std::stringstream sId;
                    sId << id;
                    std::stringstream limitText;
                    limitText << maxValue;
                    throw std::runtime_error(
                        "generated id is out of range [ id = " + sId.str() + std::string(", largest allowed  id = ")
                        + limitText.str() + std::string(" ]"));
                }
            }
        }

        template<typename T_SerialType>
        static T_SerialType getSimDataId()
        {
            uint64_t id = ++detail::counter();
            detail::serialRangeCheck<T_SerialType>(id);
            return static_cast<T_SerialType>(id);
        }

        template<typename T_Item, typename T_SerialType = uint64_t>
        struct GetTypeSerial
        {
            using ResultType = T_SerialType;
            using Type = T_Item;

            static ResultType const uid(uint64_t maxValue = std::numeric_limits<ResultType>::max())
            {
                uint64_t const id = detail::TypeSerialStore<Type>::id;
                detail::serialRangeCheck<T_SerialType>(id);
                return static_cast<ResultType>(id);
            }
        };

    }

}
