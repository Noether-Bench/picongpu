
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/placement/detail/RealToMacroSplit_iface.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct StochasticImpl
                {
                    template<typename T_RandomGenerator, typename T_ParticleRef>
                    HOST_DEVICE_INLINE void operator()(T_RandomGenerator& rng, T_ParticleRef& particle)
                    {
                        vecD_X scratchPos;

                        for(uint32_t d = 0; d < spatialDims; ++d)
                            scratchPos[d] = rng();

                        particle[position_] = scratchPos;
                        particle[weighting_] = m_macroWeight;
                    }

                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
                    {
                        return placement::detail::RealToMacroSplit{}(
                            expectedPartsPerCell,
                            T_ParamHolder::macroPerCellCount,
                            m_macroWeight);
                    }

                    scalar_X m_macroWeight;
                };

            }
        }
    }
}
