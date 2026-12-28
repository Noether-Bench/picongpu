
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/placement/generic/Free_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace placement
        {
            namespace acc
            {
                template<typename T_ParamHolder>
                struct LatticeImpl
                {
                    static constexpr uint32_t latticeCapacity
                        = acclib::math::CT::extentProd<typename T_ParamHolder::particleGridShape>::type::value;

                    HOST_DEVICE_INLINE static scalar_X weightPerMacro(scalar_X const expectedPartsPerCell, uint32_t const macroCount)
                    {
                        if(macroCount > 0u)
                            return expectedPartsPerCell / scalar_X(macroCount);
                        return scalar_X(0.0);
                    }

                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
                    {
                        if(latticeCapacity <= m_latticeIndex)
                            m_latticeIndex = latticeCapacity - 1u;

                        NdVector<spatialDims> const latticeCoordinate
                            = acclib::math::linearToNdCoords(m_numPtclDirection, static_cast<int>(m_latticeIndex));

                        vecD_X latticePosition;
                        for(uint32_t i = 0; i < spatialDims; ++i)
                        {
                            scalar_X const spacing = scalar_X(1.0) / scalar_X(m_numPtclDirection[i]);
                            latticePosition[i] = scalar_X(latticeCoordinate[i]) * spacing + spacing * scalar_X(0.5);
                        }

                        particle[position_] = latticePosition;
                        particle[weighting_] = m_macroWeight;

                        --m_latticeIndex;
                    }

                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE uint32_t macroCountForCell(scalar_X const expectedPartsPerCell)
                    {
                        m_numPtclDirection = T_ParamHolder::particleGridShape::toRuntimeVector();

                        uint32_t macroCount = latticeCapacity;
                        m_macroWeight = weightPerMacro(expectedPartsPerCell, macroCount);

                        while(m_macroWeight < MIN_MACRO_WEIGHT && macroCount > 0u)
                        {
                            macroCount = shrinkDominantAxis();
                            m_macroWeight = weightPerMacro(expectedPartsPerCell, macroCount);
                        }
                        m_latticeIndex = macroCount - 1u;
                        return macroCount;
                    }

                private:
                    HOST_DEVICE_INLINE uint32_t shrinkDominantAxis()
                    {
                        uint32_t dominant_axis = 0u;
                        for(uint32_t i = 1; i < spatialDims; ++i)
                        {
                            if(m_numPtclDirection[i] > m_numPtclDirection[dominant_axis])
                                dominant_axis = i;
                        }
                        m_numPtclDirection[dominant_axis] -= 1u;
                        return m_numPtclDirection.componentProduct();
                    }

                    ACCLIB_ALIGN(m_numPtclDirection, NdVector<spatialDims>);
                    scalar_X m_macroWeight;
                    uint32_t m_latticeIndex;
                };

            }
        }
    }
}
