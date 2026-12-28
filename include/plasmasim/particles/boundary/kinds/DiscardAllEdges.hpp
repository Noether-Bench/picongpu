
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/boundary/Utility.hpp"
#include "plasmasim/particles/functor/misc/ParameterHolder.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/OriginAwareFunctor.hpp"

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            struct DiscardAllEdgesParameters
            {
                acclib::NdVector<spatialDims> interiorLowerBound;

                acclib::NdVector<spatialDims> interiorUpperBound;
            };

            struct DiscardParticleIfOutsideAnyEdge
                : public functor::misc::ParameterHolder<DiscardAllEdgesParameters>
            {
                static constexpr char const* name = "absorbParticleIfOutsideAnyBoundary";

                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE void operator()(NdVector<spatialDims> const& cellIdxFromGlobalOrigin, T_ParticleRef& particle)
                {
                    for(uint32_t d = 0; d < spatialDims; d++)
                        if((cellIdxFromGlobalOrigin[d] < m_settings.interiorLowerBound[d])
                           || (cellIdxFromGlobalOrigin[d] >= m_settings.interiorUpperBound[d]))
                            particle[multiplicityTag_] = 0;
                }
            };

            template<typename T_ParticleGroup>
            inline void purgeOutsideParticles(T_ParticleGroup& species, uint32_t currentStep)
            {
                acclib::NdVector<spatialDims> interiorLowerBound, interiorUpperBound;
                queryInteriorBounds(species, interiorLowerBound, interiorUpperBound);
                DiscardParticleIfOutsideAnyEdge::parameters().interiorLowerBound = interiorLowerBound;
                DiscardParticleIfOutsideAnyEdge::parameters().interiorUpperBound = interiorUpperBound;
                using TotalCellOffsetOp = manipulators::singlePtcl::OriginAwareFunctor<DiscardParticleIfOutsideAnyEdge>;
                particles::manipulate<TotalCellOffsetOp, T_ParticleGroup>(currentStep);
                species.compactAllHoles();
            }

        }
    }
}
