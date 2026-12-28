
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/RelocateParticle.hpp"
#include "plasmasim/particles/boundary/ApplyImpl.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"
#include "plasmasim/particles/boundary/Parameters.hpp"
#include "plasmasim/particles/boundary/Utility.hpp"
#include "plasmasim/particles/functor/misc/ParameterHolder.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/OriginAwareFunctor.hpp"

#include <cstdint>
#include <limits>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            struct BounceParticleIfOutside : public functor::misc::ParameterHolder<Parameters>
            {
                static constexpr char const* name = "reflectParticleIfOutside";

                template<typename T_Coord>
                HOST_DEVICE_INLINE static T_Coord mirroredCoordinate(T_Coord const x, bool const beyondUpperBound)
                {
                    if(beyondUpperBound)
                        return -x - std::numeric_limits<scalar_X>::epsilon();
                    return 2.0_X - x;
                }

                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE void operator()(NdVector<spatialDims> const& cellIdxFromGlobalOrigin, T_ParticleRef& particle)
                {
                    uint32_t const axis = m_settings.axis;
                    auto const axisCell = cellIdxFromGlobalOrigin[axis];
                    if((axisCell >= m_settings.interiorLowerBound) && (axisCell < m_settings.interiorUpperBound))
                        return;

                    auto pos = particle[position_];
                    pos[axis] = mirroredCoordinate(pos[axis], axisCell >= m_settings.interiorUpperBound);

                    particle[momentum_][axis] = -particle[momentum_][axis];
                    relocateParticle(particle, pos);
                }
            };

            template<>
            struct ApplyImpl<Kind::Bounce>
            {
                template<typename T_ParticleGroup>
                void operator()(T_ParticleGroup& species, uint32_t exchangeMode, uint32_t currentStep)
                {
                    acclib::NdVector<spatialDims> interiorLowerBound, interiorUpperBound;
                    queryInteriorBounds(species, exchangeMode, interiorLowerBound, interiorUpperBound);
                    auto const axis = acclib::boundary::exchangeAxis(exchangeMode);
                    if(axis >= spatialDims)
                        throw std::runtime_error("The used exchange results into an invalid selected axis.");
                    BounceParticleIfOutside::parameters().axis = axis;
                    BounceParticleIfOutside::parameters().interiorLowerBound = interiorLowerBound[axis];
                    BounceParticleIfOutside::parameters().interiorUpperBound = interiorUpperBound[axis];
                    auto const tilerFactory = getTilerFactory(species, exchangeMode);
                    using TotalCellOffsetOp = manipulators::singlePtcl::OriginAwareFunctor<BounceParticleIfOutside>;
                    particles::manipulate<TotalCellOffsetOp, T_ParticleGroup>(currentStep, tilerFactory);

                    species.shiftBetweenTileCells(tilerFactory, acclib::TileCellSweep::All);
                }
            };

        }
    }
}
