
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/placement/detail/RealToMacroSplit_iface.hpp"
#include "plasmasim/particles/placement/generic/RandomizedFunctor_iface.hpp"

#include <boost/mpl/integral_c.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct StochasticPositionWeightImpl
                {
                    template<typename T_RandomGenerator>
                    HOST_DEVICE_INLINE static vecD_X drawInCellPosition(T_RandomGenerator& rng)
                    {
                        vecD_X scratchPos;
                        for(uint32_t d = 0; d < spatialDims; ++d)
                            scratchPos[d] = rng();
                        return scratchPos;
                    }

                    template<typename T_RandomGenerator, typename T_ParticleRef>
                    HOST_DEVICE_INLINE void operator()(T_RandomGenerator& rng, T_ParticleRef& particle)
                    {
                        particle[position_] = drawInCellPosition(rng);

                        scalar_X weighting = m_remaining.weight;
                        if(m_remaining.macroCount <= 1)
                        {
                            m_remaining.weight = 0.0_X;
                            m_remaining.macroCount = 0;
                        }
                        else
                        {
                            weighting = rng() * 2.0_X * m_meanWeight;
                            weighting = math::min(weighting, m_remaining.weight);
                            m_remaining.weight -= weighting;
                            m_remaining.macroCount--;
                        }
                        particle[weighting_] = weighting + MIN_MACRO_WEIGHT;
                    }

                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
                    {
                        m_remaining.macroCount = placement::detail::RealToMacroSplit{}(
                            expectedPartsPerCell,
                            T_ParamHolder::macroPerCellCount,
                            m_meanWeight);
                        reserveMinimumWeight();
                        return m_remaining.macroCount;
                    }

                    HOST_DEVICE_INLINE void reserveMinimumWeight()
                    {
                        m_meanWeight = math::max(m_meanWeight - MIN_MACRO_WEIGHT, 0.0_X);
                        m_remaining.weight = m_meanWeight * m_remaining.macroCount;
                    }

                    struct RemainingBudget
                    {
                        scalar_X weight;
                        uint32_t macroCount;
                    };

                    scalar_X m_meanWeight;

                    RemainingBudget m_remaining;
                };

            }
        }
    }
}
