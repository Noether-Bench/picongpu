

#include <atomic>
#include <csignal>

namespace acclib
{
    namespace signal
    {
        namespace detail
        {
            namespace
            {
                std::atomic<int> gCheckpointCount = 0;
                std::atomic<int> gStopCount = 0;
                std::atomic<int> gSignalLatched = 0;
            }

            void countCheckpointSignal(int)
            {
                gCheckpointCount += 1;
            }

            void countStopSignal(int)
            {
                gStopCount += 1;
            }

            void countCheckpointAndStopSignal(int)
            {
                gCheckpointCount += 1;
                gStopCount += 1;
            }
        }

        void installSignalHandlers()
        {
#ifndef _WIN32
            std::signal(SIGHUP, detail::countStopSignal);
            std::signal(SIGINT, detail::countStopSignal);
            std::signal(SIGQUIT, detail::countStopSignal);
            std::signal(SIGABRT, detail::countStopSignal);
            std::signal(SIGUSR1, detail::countCheckpointSignal);
            std::signal(SIGUSR2, detail::countStopSignal);
            std::signal(SIGALRM, detail::countCheckpointAndStopSignal);
            std::signal(SIGTERM, detail::countStopSignal);
#endif
        }

        bool received()
        {
            if(detail::gSignalLatched)
                return false;

            bool anySignalSeen
                = detail::gCheckpointCount.load() != 0 || detail::gStopCount.load() != 0;
            if(anySignalSeen)
                detail::gSignalLatched = 1;
            return anySignalSeen;
        }

        void release(bool checkpointDone, bool stopDone)
        {
            if(detail::gSignalLatched)
            {
                if(checkpointDone)
                    detail::gCheckpointCount -= 1;
                if(stopDone)
                    detail::gStopCount -= 1;
            }
            detail::gSignalLatched = 0;
        }

        bool wantsCheckpoint()
        {
            auto checkpointFlag = detail::gCheckpointCount.load() != 0;
            return checkpointFlag;
        }

        bool wantsStop()
        {
            auto stopPending
                = detail::gStopCount.load() != 0 && detail::gCheckpointCount.load() <= 1;
            return stopPending;
        }
    }
}
