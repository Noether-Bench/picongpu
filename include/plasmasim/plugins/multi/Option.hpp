
#pragma once

#include <boost/program_options.hpp>

#include <exception>
#include <sstream>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace plugins
    {
        namespace multi
        {
            template<typename T_Elem>
            struct Option : public std::vector<T_Elem>
            {
                using ValueVector = std::vector<T_Elem>;

                using ValueType = T_Elem;

                Option(std::string const& name, std::string const& description, ValueType const& defaultValue)
                    : m_name(name)
                    , m_description(description)
                    , m_fallbackValue(defaultValue)
                    , m_hasFallbackValue(true)
                {
                }

                Option(std::string const& name, std::string const& description)
                    : m_name(name)
                    , m_description(description)

                {
                }

                std::string getName() const
                {
                    return m_name;
                }

                std::string getDescription()
                {
                    return m_description;
                }

                void declareOptions(
                    boost::program_options::options_description& desc,
                    std::string const& prefix = std::string{},
                    std::string const& extraDescription = std::string{})
                {
                    std::string printFallback;
                    if(m_hasFallbackValue)
                        printFallback = std::string(" | default: ") + getFallbackAsStr();

                    desc.add_options()(
                        (prefix + "." + getName()).c_str(),
                        boost::program_options::value(getValueVectorPtr())->multitoken(),
                        (getDescription() + extraDescription + printFallback).c_str());
                }

                bool hasFallback() const
                {
                    return m_hasFallbackValue;
                }

                T_Elem getDefault()
                {
                    if(!m_hasFallbackValue)
                        throw std::runtime_error(
                            std::string("There is no default value defined for the option: ") + getName());
                    return m_fallbackValue;
                }

                void setFallback(T_Elem const& defaultValue)
                {
                    m_hasFallbackValue = true;
                    m_fallbackValue = defaultValue;
                }

                std::string getFallbackAsStr()
                {
                    std::stringstream ss;
                    ss << getDefault();
                    return ss.str();
                }

                bool optionIsSet(uint32_t idx) const
                {
                    return idx < ValueVector::size();
                }

                T_Elem get(uint32_t idx) const
                {
                    if(!optionIsSet(idx))
                    {
                        if(!m_hasFallbackValue)
                            throw std::runtime_error(
                                std::string(
                                    "There is no default value defined for the option " + getName()
                                    + " and idx is out of range"));
                        return m_fallbackValue;
                    }

                    return ValueVector::operator[](idx);
                }

            private:
                std::string const m_name;
                std::string const m_description;

                T_Elem m_fallbackValue;
                bool m_hasFallbackValue = false;

                ValueVector* getValueVectorPtr()
                {
                    return static_cast<ValueVector*>(this);
                }
            };

        }
    }
}
