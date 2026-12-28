
#pragma once

#include "acclib/Environment.hpp"
#include "acclib/random/Random.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    namespace random
    {
        template<class T_PrngProvider>
        struct PrngHandle
        {
            using PrngProvider = T_PrngProvider;
            static constexpr uint32_t prngDim = PrngProvider::dim;
            using PrngStateBox = typename PrngProvider::FieldViewType;
            using PrngMethod = typename PrngProvider::PrngMethod;
            using PrngState = typename PrngMethod::TaskPhaseType;
            using PrngSpace = acclib::NdVector<prngDim>;

            template<class T_Sampler>
            struct SamplerStreamType
            {
                using Distribution = typename T_Sampler::template withRngMethod<PrngMethod>::type;
                using type = Random<Distribution, PrngMethod, PrngState*>;
            };

            PrngHandle(PrngStateBox const& prngStateBox) : m_prngStateBox(prngStateBox)
            {
            }

            HOST_DEVICE_INLINE void init(PrngSpace const& tileCellCoord)
            {
                m_prngStateBox = m_prngStateBox.shift(tileCellCoord);
            }

            HOST_DEVICE_INLINE PrngState& readState()
            {
                return m_prngStateBox(PrngSpace::create(0));
            }

            HOST_DEVICE_INLINE PrngState& operator*()
            {
                return m_prngStateBox(PrngSpace::create(0));
            }

            HOST_DEVICE_INLINE PrngState& operator->()
            {
                return m_prngStateBox(PrngSpace::create(0));
            }

            template<class T_Sampler>
            HOST_DEVICE_INLINE typename SamplerStreamType<T_Sampler>::type bindSampler()
            {
                return typename SamplerStreamType<T_Sampler>::type(&readState());
            }

        protected:
            ACCLIB_ALIGN(m_prngStateBox, PrngStateBox);
        };

    }
}
