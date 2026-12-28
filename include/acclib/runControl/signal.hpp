

#pragma once

namespace acclib
{
    namespace signal
    {
        namespace detail
        {
            void countCheckpointSignal(int signal);

            void countStopSignal(int signal);

            void countCheckpointAndStopSignal(int signal);
        }

        void installSignalHandlers();

        bool received();

        void release(bool checkpointDone, bool stopDone);

        bool wantsCheckpoint();

        bool wantsStop();

    }
}
