#include <chrono>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>

namespace plasmasim
{
    namespace openPMD
    {
        template<typename Clock>
        struct StampFormatters
        {
            using StampFormatter = std::function<std::string(typename Clock::time_point const&)>;

            static std::string localTimeText(typename Clock::time_point const& instant)
            {
                std::stringstream res;
                std::time_t now_c = Clock::to_time_t(instant);
                res << std::put_time(std::localtime(&now_c), "%F %T") << '.' << std::setfill('0') << std::setw(3)
                    << std::chrono::duration_cast<std::chrono::milliseconds>(instant.time_since_epoch()).count()
                           % 1000;
                return res.str();
            }

            static std::string millisSinceEpoch(typename Clock::time_point const& instant)
            {
                return std::to_string(
                    std::chrono::duration_cast<std::chrono::milliseconds>(instant.time_since_epoch()).count());
            }
        };

        template<bool enable = true, typename Clock = std::chrono::system_clock>
        class TimeStampLog
        {
        public:
            using time_point = typename Clock::time_point;
            using duration = typename Clock::duration;

            using StampFormatter = typename StampFormatters<Clock>::StampFormatter;
            using StampResult_t = std::pair<time_point, duration>;

            std::string const filename;

            TimeStampLog(std::string filename);
            ~TimeStampLog();

            template<typename Duration>
            auto now(
                std::string description,
                std::string separator = "\t",
                StampFormatter = &StampFormatters<Clock>::millisSinceEpoch) -> StampResult_t;

            auto append(std::string const&) -> void;

            auto flush() -> void;

        private:
            std::fstream m_fileStream;
            bool m_openPending = true;
            time_point m_lastStamp;

            auto lazyStream(std::string const& separator) -> std::fstream&;
        };

        template<bool enable, typename Clock>
        TimeStampLog<enable, Clock>::TimeStampLog(std::string _logFile)
            : filename(std::move(_logFile))
            , m_openPending(true)
        {
        }

        template<bool enable, typename Clock>
        TimeStampLog<enable, Clock>::~TimeStampLog()
        {
            if(!m_openPending)
            {
                m_fileStream << std::endl;
            }
        }

        template<bool enable, typename Clock>
        template<typename Duration>
        auto TimeStampLog<enable, Clock>::now(std::string description, std::string separator, StampFormatter stampFormatter)
            -> StampResult_t
        {
            auto& stream = lazyStream(separator);
            auto instant = Clock::now();
            auto delta = instant - m_lastStamp;
            m_lastStamp = instant;
            std::string stampText = stampFormatter(instant);
            stream << '\n'
                   << std::move(stampText) << separator << std::chrono::duration_cast<Duration>(delta).count()
                   << separator << description;
            return std::make_pair(instant, delta);
        }

        template<bool enable, typename Clock>
        auto TimeStampLog<enable, Clock>::append(std::string const& str) -> void
        {
            m_fileStream << str;
        }

        template<bool enable, typename Clock>
        auto TimeStampLog<enable, Clock>::flush() -> void
        {
            m_fileStream << std::flush;
        }

        template<bool enable, typename Clock>
        auto TimeStampLog<enable, Clock>::lazyStream(std::string const& separator) -> std::fstream&
        {
            if(m_openPending)
            {
                m_fileStream = std::fstream(filename, std::ios_base::out | std::ios_base::app);
                m_lastStamp = Clock::now();
                m_fileStream << "timestamp" << separator << "difftime" << separator << "description";
                m_openPending = false;
            }
            return m_fileStream;
        }

        template<typename Clock>
        class TimeStampLog<false, Clock>
        {
        public:
            using StampResult_t = void;

            TimeStampLog()
            {
            }

            TimeStampLog(std::string)
            {
            }

            template<typename, typename... Args>
            inline auto now(Args&&...) -> StampResult_t
            {
            }

            template<typename... Args>
            inline auto append(Args&&...) -> void
            {
            }

            template<typename... Args>
            inline auto flush(Args&&...) -> void
            {
            }
        };

    }
}
