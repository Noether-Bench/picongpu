
#pragma once

#include <acclib/boost_compat.hpp>

#include <boost/format.hpp>

#include <cstdint>
#include <iostream>
#include <string>

namespace acclib
{
    template<class LevelType>
    std::string queryLevelName(LevelType const& dummy)
    {
        return std::string("UNDEFINED_LVL");
    }

    template<uint64_t level_bits_, class owner_>
    struct LevelTag
    {
        using Parent = owner_;
        static constexpr uint64_t lvl = level_bits_;

        template<class OtherLevelTag>
        LevelTag<(OtherLevelTag::lvl | lvl), owner_> operator+(OtherLevelTag const&)
        {
            return LevelTag<(OtherLevelTag::lvl | lvl), owner_>();
        }
    };

    namespace emitter_detail
    {
        template<class LogLevel>
        class LogEmitter
        {
        private:
            using LevelOwner = typename LogLevel::Parent;
            static constexpr uint64_t levelSet = LogLevel::lvl;

        public:
            LogEmitter(char const* msg) : fmt(msg)
            {
            }

            ~LogEmitter()
            {
                using LevelType = LevelTag<(levelSet & LevelOwner::active_levels), LevelOwner>;
                if constexpr(static_cast<bool>(levelSet & LevelOwner::active_levels))
                {
                    std::cout << LevelOwner::getName() << " " << queryLevelName(LevelType()) << "("
                              << (levelSet & LevelOwner::active_levels) << ")"
                              << " | " << fmt << std::endl;
                }
            }

            template<typename T>
            LogEmitter& operator%(T value)
            {
                if constexpr(static_cast<bool>(levelSet & LevelOwner::active_levels))
                    fmt % value;
                return *this;
            }

        protected:
            boost::format fmt;
        };

    }

    template<class LevelTag>
    emitter_detail::LogEmitter<LevelTag> log(char const* msg)
    {
        return emitter_detail::LogEmitter<LevelTag>(msg);
    }

    template<class LevelTag>
    emitter_detail::LogEmitter<LevelTag> log(LevelTag const, char const* msg)
    {
        return emitter_detail::LogEmitter<LevelTag>(msg);
    }


}
