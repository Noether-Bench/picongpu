
#pragma once

#include "acclib/types.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

namespace acclib
{
    class StopWatch
    {
    public:
        StopWatch()
        {
            start = end = readClockMs();
        }

        static double readClockMs()
        {
            auto time(Clock::now().time_since_epoch());
            auto timestamp = std::chrono::duration_cast<Milliseconds>(time).count();
            return static_cast<double>(timestamp);
        }

        double markStart()
        {
            return start = readClockMs();
        }

        double markEnd()
        {
            return end = readClockMs();
        }

        double getElapsedMs()
        {
            return end - start;
        }

        std::string formatElapsed()
        {
            return formatElapsedTime(getElapsedMs());
        }

        static std::string formatElapsedTime(double span_ms)
        {
            std::chrono::hh_mm_ss hms_split{std::chrono::milliseconds(static_cast<long long>(span_ms))};

            auto const h = hms_split.hours().count();
            auto const m = hms_split.minutes().count();
            auto const s = hms_split.seconds().count();
            auto const ms = hms_split.subseconds().count();

            std::ostringstream textStream;

            if(h > 0)
            {
                textStream << std::setw(2) << h << "h " << std::setw(2) << m << "min " << std::setw(2) << s << "sec "
                       << std::setw(3) << ms << "msec";
            }
            else if(m > 0)
            {
                textStream << std::setw(2) << m << "min " << std::setw(2) << s << "sec " << std::setw(3) << ms << "msec";
            }
            else if(s > 0)
            {
                textStream << std::setw(2) << s << "sec " << std::setw(3) << ms << "msec";
            }
            else
            {
                textStream << std::setw(3) << ms << "msec";
            }

            return textStream.str();
        }

    private:
        using Clock = std::chrono::high_resolution_clock;
        template<class Duration>
        using TimePoint = std::chrono::time_point<Clock, Duration>;
        using Milliseconds = std::chrono::milliseconds;

        double start;
        double end;
    };
}
