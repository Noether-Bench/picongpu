
#pragma once

#include "acclib/attribute/FunctionQualifiers.hpp"

#include <iostream>
#include <map>
#include <string>

namespace acclib
{
    namespace traits
    {
        struct PropertyTree : public std::map<std::string, PropertyTree>
        {
            using PropertyTreeMap = std::map<std::string, PropertyTree>;

            PropertyTree() = default;

            PropertyTree(std::string const& key, std::string const& entryText) : value(entryText)
            {
                (*this)[key] = entryText;
            }

            PropertyTree& operator=(std::string const& entryText)
            {
                value = entryText;
                return *this;
            }

            std::string value;
        };

        HOST_INLINE std::ostream& operator<<(std::ostream& out, PropertyTree const& property)
        {
            out << property.value;
            return out;
        }

        template<typename T_Item>
        struct SolverLabelTraits
        {
            static PropertyTree get()
            {
                return T_Item::describeProperties();
            }
        };

        template<typename T_Item>
        struct GetPropertyTree : public PropertyTree
        {
            GetPropertyTree() : PropertyTree(SolverLabelTraits<T_Item>::get())
            {
            }
        };

        template<typename T_Item>
        HOST_INLINE PropertyTree describeProperties(T_Item const&)
        {
            return GetPropertyTree<T_Item>()();
        }

    }
}
