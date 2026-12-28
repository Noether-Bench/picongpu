
#pragma once

#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        template<class T_PrngMethod>
        class PrngState
        {
        public:
            using PrngMethod = T_PrngMethod;
            using TaskPhaseType = typename PrngMethod::TaskPhaseType;

            HOST_DEVICE_INLINE PrngState() = default;

            HOST_DEVICE_INLINE PrngState(TaskPhaseType const& other) : state(other)
            {
            }

            HOST_DEVICE_INLINE TaskPhaseType& readState()
            {
                return state;
            }

        private:
            ACCLIB_ALIGN8(TaskPhaseType, ) state;
        };

    }
}

namespace acclib
{
    namespace random
    {
        template<
            class T_Sampler,
            class T_PrngMethod,
            class T_PrngStatePtrOrHandle = typename T_PrngMethod::TaskPhaseType*>
        struct Random
            : private T_Sampler
            , private T_PrngStatePtrOrHandle
        {
            using PrngMethod = T_PrngMethod;
            using PrngHandle = T_PrngStatePtrOrHandle;
            using Distribution = T_Sampler;
            using result_type = typename Distribution::result_type;

            template<class T_PrngStateBoxOrHandle>
            HOST_INLINE explicit Random(T_PrngStateBoxOrHandle const& prngStateBox) : PrngHandle(prngStateBox)
            {
            }

            template<typename T_CellIndex>
            HOST_DEVICE_INLINE void init(T_CellIndex const& tileCellCoord)
            {
                PrngHandle::init(tileCellCoord);
            }

            template<typename T_Executor>
            DEVICE_INLINE result_type operator()(T_Executor const& worker)
            {
                return Distribution::operator()(worker, PrngHandle::readState());
            }
        };

        template<class T_Sampler, class T_PrngMethod, class T_PrngState>
        struct Random<T_Sampler, T_PrngMethod, T_PrngState*> : private T_Sampler
        {
            using PrngMethod = T_PrngMethod;
            using PrngState = T_PrngState;
            using Distribution = T_Sampler;
            using result_type = typename Distribution::result_type;

            HOST_DEVICE_INLINE Random() : m_prngState(nullptr)
            {
            }

            HOST_DEVICE_INLINE Random(PrngState* m_prngState) : m_prngState(m_prngState)
            {
            }

            template<typename T_Executor>
            DEVICE_INLINE result_type operator()(T_Executor const& worker)
            {
                return Distribution::operator()(worker, *m_prngState);
            }

        protected:
            ACCLIB_ALIGN(m_prngState, PrngState*);
        };

    }
}
