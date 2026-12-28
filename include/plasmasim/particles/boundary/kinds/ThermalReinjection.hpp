
#pragma once

#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/Manipulate_iface.hpp"
#include "plasmasim/particles/boundary/ApplyImpl.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"
#include "plasmasim/particles/boundary/Parameters.hpp"
#include "plasmasim/particles/boundary/Utility.hpp"
#include "plasmasim/particles/functor/misc/ParameterHolder.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/position/CellOffsetWithRng.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/boundary/Utility.hpp>
#include <acclib/random/distributions/distributions.hpp>

#include <cmath>
#include <cstdint>
#include <limits>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            template<typename T_ParticleGroup>
            HOST_INLINE scalar_X queryTargetTemperature(T_ParticleGroup const& species, uint32_t exchangeMode)
            {
                uint32_t axis = acclib::boundary::exchangeAxis(exchangeMode);
                if(axis >= spatialDims)
                    throw std::runtime_error("The used exchange results into an invalid selected axis.");
                return species.boundaryConfig()[axis].temperature;
            }

            struct ThermalizeParameters
            {
                scalar_X temperature;

                uint32_t axis;

                acclib::NdVector<spatialDims> interiorLowerBoundAll;

                acclib::NdVector<spatialDims> interiorUpperBoundAll;
            };

            struct ThermalizeParticleIfOutside : public functor::misc::ParameterHolder<ThermalizeParameters>
            {
                static constexpr char const* name = "reflectThermalIfOutside";

                HOST_INLINE ThermalizeParticleIfOutside() : energyScale(thermalEnergyInUnits(m_settings.temperature))
                {
                }

                template<typename T_RandomGenerator, typename T_ParticleRef>
                HOST_DEVICE_INLINE void operator()(
                    NdVector<spatialDims> const& cellIdxFromGlobalOrigin,
                    T_RandomGenerator& rng,
                    T_ParticleRef& particle)
                {
                    auto const edgeCrossSign = crossingSigns(cellIdxFromGlobalOrigin);
                    if(!edgeCrossSign[m_settings.axis])
                        return;

                    scalar_X const particleWeight = particle[weighting_];
                    scalar_X const mass = plasmasim::traits::attribute::particleMassOf(particleWeight, particle);
                    vec3_X mom = particle[momentum_];
                    auto velocityFunctor = MomentumVelocity{};
                    auto velocityIncoming = velocityFunctor(mom, mass);

                    drawInwardMomentum(rng, edgeCrossSign, thermalSpread(particleWeight, mass), mom);
                    particle[momentum_] = mom;

                    auto pos = particle[position_];
                    scalar_X const firstCrossDelay = earliestCrossingDelay(pos, velocityIncoming, edgeCrossSign);
                    auto velocityOutgoing = velocityFunctor(mom, mass);
                    moveBackInside(pos, velocityOutgoing, velocityIncoming, firstCrossDelay, edgeCrossSign);
                    relocateParticle(particle, pos);
                }

            private:
                HOST_DEVICE_INLINE acclib::NdVector<spatialDims> crossingSigns(
                    NdVector<spatialDims> const& cellIdxFromGlobalOrigin) const
                {
                    auto edgeCrossSign = acclib::NdVector<spatialDims>::create(0);
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        if(cellIdxFromGlobalOrigin[d] < m_settings.interiorLowerBoundAll[d])
                            edgeCrossSign[d] = -1;
                        else if(cellIdxFromGlobalOrigin[d] >= m_settings.interiorUpperBoundAll[d])
                            edgeCrossSign[d] = 1;
                        else
                            edgeCrossSign[d] = 0;
                    }
                    return edgeCrossSign;
                }

                HOST_DEVICE_INLINE scalar_X thermalSpread(scalar_X const particleWeight, scalar_X const mass) const
                {
                    scalar_X const weightedEnergy = energyScale * particleWeight;
                    return static_cast<scalar_X>(math::sqrt(precisionConvert<rootFn_X>(weightedEnergy * mass)));
                }

                template<typename T_RandomGenerator>
                HOST_DEVICE_INLINE static void drawInwardMomentum(
                    T_RandomGenerator& rng,
                    acclib::NdVector<spatialDims> const& edgeCrossSign,
                    scalar_X const standardDeviation,
                    vec3_X& mom)
                {
                    for(uint32_t d = 0; d < spatialDims; d++)
                        mom[d] = rng() * standardDeviation;
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        if(edgeCrossSign[d] > 0)
                            mom[d] = -math::abs(mom[d]);
                        else if(edgeCrossSign[d] < 0)
                            mom[d] = math::abs(mom[d]);
                    }
                }

                template<typename T_Position, typename T_Speed>
                HOST_DEVICE_INLINE static scalar_X earliestCrossingDelay(
                    T_Position const& pos,
                    T_Speed const& velocityIncoming,
                    acclib::NdVector<spatialDims> const& edgeCrossSign)
                {
                    scalar_X firstCrossDelay = 0._X;
                    auto const epsilon = std::numeric_limits<scalar_X>::epsilon();
                    auto const cellExtent = sim.scaledUnits.getCellExtent();
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        auto crossingDelay = 0.0_X;
                        if(edgeCrossSign[d] > 0)
                            crossingDelay = pos[d] * cellExtent[d] / (velocityIncoming[d] + epsilon);
                        else if(edgeCrossSign[d] < 0)
                            crossingDelay
                                = (1.0_X - pos[d]) * cellExtent[d] / (-velocityIncoming[d] - epsilon);
                        firstCrossDelay = math::max(firstCrossDelay, crossingDelay);
                    }
                    return firstCrossDelay;
                }

                template<typename T_Position, typename T_Speed>
                HOST_DEVICE_INLINE static void moveBackInside(
                    T_Position& pos,
                    T_Speed const& velocityOutgoing,
                    T_Speed const& velocityIncoming,
                    scalar_X const firstCrossDelay,
                    acclib::NdVector<spatialDims> const& edgeCrossSign)
                {
                    auto const cellExtent = sim.scaledUnits.getCellExtent();
                    for(uint32_t d = 0; d < spatialDims; d++)
                        pos[d] += (velocityOutgoing[d] - velocityIncoming[d]) * firstCrossDelay / cellExtent[d];
                    auto const epsilon = std::numeric_limits<scalar_X>::epsilon();
                    for(uint32_t d = 0; d < spatialDims; d++)
                    {
                        if((edgeCrossSign[d] > 0) && (pos[d] >= -epsilon))
                            pos[d] = -epsilon;
                        else if((edgeCrossSign[d] < 0) && (pos[d] <= 1.0_X))
                            pos[d] = 1.0_X;
                        pos[d] = math::max(-1.0_X, math::min(pos[d], 2.0_X * (1.0_X - epsilon)));
                    }
                }

                HOST_INLINE static scalar_X thermalEnergyInUnits(scalar_X const boundaryTemperature)
                {
                    return (boundaryTemperature * sim.si.conv().electronVoltToJoule(1.0e3)) / sim.unit.energyScale();
                }

            public:
                scalar_X const energyScale;
            };

            template<>
            struct ApplyImpl<Kind::Reinject>
            {
                template<typename T_ParticleGroup>
                void operator()(T_ParticleGroup& species, uint32_t exchangeMode, uint32_t currentStep)
                {
                    if(queryEdgeOffsetCells(species, exchangeMode) <= 0)
                        throw std::runtime_error("Reinject particle boundaries require a positive offset");

                    acclib::NdVector<spatialDims> interiorLowerBoundAll, interiorUpperBoundAll;
                    queryInteriorBounds(
                        species,
                        interiorLowerBoundAll,
                        interiorUpperBoundAll);
                    ThermalizeParticleIfOutside::parameters().interiorLowerBoundAll
                        = interiorLowerBoundAll;
                    ThermalizeParticleIfOutside::parameters().interiorUpperBoundAll
                        = interiorUpperBoundAll;
                    ThermalizeParticleIfOutside::parameters().temperature = queryTargetTemperature(species, exchangeMode);
                    ThermalizeParticleIfOutside::parameters().axis = acclib::boundary::exchangeAxis(exchangeMode);
                    auto const tilerFactory = getTilerFactory(species, exchangeMode);
                    using TotalCellOffsetOp = manipulators::singlePtcl::
                        CellOffsetWithRng<ThermalizeParticleIfOutside, acclib::random::distributions::Normal<scalar_X>>;
                    particles::manipulate<TotalCellOffsetOp, T_ParticleGroup>(currentStep, tilerFactory);
                    species.shiftBetweenTileCells(tilerFactory, acclib::TileCellSweep::All);
                }
            };

        }
    }
}
