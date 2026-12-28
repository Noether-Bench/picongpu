
#pragma once

#include "acclib/debug/LogEmitter.hpp"

#include <string>

#define DEFINE_LOG_LEVEL(code, name)                                                                                     \
    typedef acclib::LevelTag<code, ownClass> name;                                                                      \
    friend inline std::string queryLevelName(const name)                                                                  \
    {                                                                                                                 \
        return std::string(#name);                                                                                    \
    }

#define __DEFINE_VERBOSE_CLASS_DEFAULT_LVL(default_level)                                                               \
    static constexpr uint64_t active_levels = default_level;                                                                \
    }

#define __DEFINE_VERBOSE_CLASS_LVLS(...)                                                                              \
    __VA_ARGS__                                                                                                       \
    __DEFINE_VERBOSE_CLASS_DEFAULT_LVL

#define DEFINE_LOG_CLASS(verboseTypeName)                                                                              \
    struct verboseTypeName                                                                                                 \
    {                                                                                                                 \
        static std::string getName()                                                                                  \
        {                                                                                                             \
            return std::string(#verboseTypeName);                                                                          \
        }                                                                                                             \
                                                                                                                      \
    private:                                                                                                          \
        typedef verboseTypeName ownClass;                                                                                 \
                                                                                                                      \
    public:                                                                                                           \
        __DEFINE_VERBOSE_CLASS_LVLS
