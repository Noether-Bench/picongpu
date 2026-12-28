
#pragma once

#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge.hpp"
#include "plasmasim/fields/sponge/pml/Pml_update.hpp"
#include "plasmasim/particles/Manipulate.hpp"
#include "plasmasim/particles/boundary/ApplyImpl.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"
#include "plasmasim/particles/boundary/Parameters.hpp"
#include "plasmasim/particles/boundary/Utility.hpp"
#include "plasmasim/particles/functor/misc/ParameterHolder.hpp"
#include "plasmasim/particles/manipulators/singlePtcl/OriginAwareFunctor.hpp"
#include "plasmasim/traits/attribute/WeightAttenuation.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

#include <acclib/Environment.hpp>
#include <acclib/boundary/Utility.hpp>
#include <acclib/mappings/kernel/IntervalTiling.hpp>
#include <acclib/traits/FlagPresence.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace boundary
        {
            namespace detail
            {
                struct DiscardParticleIfOutside : public functor::misc::ParameterHolder<Parameters>
                {
                    static constexpr char const* name = "absorbParticleIfOutside";

                    template<typename T_ParticleRef>
                    HOST_DEVICE_INLINE void operator()(NdVector<spatialDims> const& cellIdxFromGlobalOrigin, T_ParticleRef& particle)
                    {
                        if((cellIdxFromGlobalOrigin[m_settings.axis] < m_settings.interiorLowerBound)
                           || (cellIdxFromGlobalOrigin[m_settings.axis] >= m_settings.interiorUpperBound))
                            particle[multiplicityTag_] = 0;
                    }
                };

                struct AttenuateWeightsInPmlParameters
                {
                    uint32_t axis;

                    fields::sponge::pml::LocalPmlConfig stepParameters;

                    NdVector<spatialDims> localToGlobalShift;
                };

                struct AttenuateWeightsInPml : public functor::misc::ParameterHolder<AttenuateWeightsInPmlParameters>
                {
                    static constexpr char const* name = "attenuateWeightsInPml";

                    template<typename T_ParticleRef>
                    DEVICE_INLINE void operator()(NdVector<spatialDims> const& cellIdxFromGlobalOrigin, T_ParticleRef& particle)
                    {
                        auto const axis = m_settings.axis;
                        auto const stepSize = sim.scaledUnits.getStepSize();
                        auto const positionNow = axialPosition(cellIdxFromGlobalOrigin, particle);
                        auto const previousPosition
                            = positionNow - axialSpeed(particle) * stepSize / sim.scaledUnits.getCellExtent()[axis];

                        auto const attenuationIntegral = fields::sponge::pml::sigmaIntegral(
                            m_settings.stepParameters,
                            axis,
                            previousPosition,
                            positionNow,
                            stepSize);
                        plasmasim::traits::attribute::attenuateWeight(
                            particle,
                            particles::MIN_MACRO_WEIGHT,
                            math::exp(-attenuationIntegral));
                    }

                private:
                    template<typename T_ParticleRef>
                    DEVICE_INLINE auto axialSpeed(T_ParticleRef& particle) const
                    {
                        auto velocityFunctor = MomentumVelocity{};
                        return velocityFunctor(
                            particle[momentum_],
                            plasmasim::traits::attribute::particleMassOf(particle[weighting_], particle))[m_settings.axis];
                    }

                    template<typename T_ParticleRef>
                    DEVICE_INLINE auto axialPosition(
                        NdVector<spatialDims> const& cellIdxFromGlobalOrigin,
                        T_ParticleRef& particle) const
                    {
                        auto const cellInTile = cellIdxFromGlobalOrigin - m_settings.localToGlobalShift;
                        return (precisionConvert<scalar_X>(cellInTile) + particle[position_])[m_settings.axis];
                    }
                };

            }

            template<>
            struct ApplyImpl<Kind::Sink>
            {
                template<typename T_ParticleGroup>
                void operator()(T_ParticleGroup& species, uint32_t const exchangeMode, uint32_t const currentStep)
                {
                    purgeOutsideParticles(species, exchangeMode, currentStep);
                    attenuateWeightsInPml(species, exchangeMode, currentStep);
                }

            private:
                template<typename T_ParticleGroup>
                HOST_INLINE static void purgeOutsideParticles(T_ParticleGroup& species, uint32_t exchangeMode, uint32_t currentStep)
                {
                    acclib::NdVector<spatialDims> interiorLowerBound, interiorUpperBound;
                    queryInteriorBounds(species, exchangeMode, interiorLowerBound, interiorUpperBound);
                    auto const axis = acclib::boundary::exchangeAxis(exchangeMode);
                    if(axis >= spatialDims)
                        throw std::runtime_error("The used exchange results into an invalid selected axis.");
                    detail::DiscardParticleIfOutside::parameters().axis = axis;
                    detail::DiscardParticleIfOutside::parameters().interiorLowerBound = interiorLowerBound[axis];
                    detail::DiscardParticleIfOutside::parameters().interiorUpperBound = interiorUpperBound[axis];
                    auto const tilerFactory = getTilerFactory(species, exchangeMode);
                    using TotalCellOffsetOp = manipulators::singlePtcl::OriginAwareFunctor<detail::DiscardParticleIfOutside>;
                    particles::manipulate<TotalCellOffsetOp, T_ParticleGroup>(currentStep, tilerFactory);
                    species.compactHoles(tilerFactory);
                }

                template<typename T_ParticleGroup>
                HOST_INLINE static void attenuateWeightsInPml(
                    T_ParticleGroup& species,
                    uint32_t const exchangeMode,
                    uint32_t const currentStep)
                {
                    using DepositsCurrentTrait = typename FlagPresence<typename T_ParticleGroup::PageType, current<>>::type;
                    if(!DepositsCurrentTrait::value)
                        return;

                    auto const tilingDescription = species.cellDescriptor();
                    auto& damperImpl = fields::sponge::AbsorberBase::getActiveBase(tilingDescription);
                    auto const kind = damperImpl.getAbsorberKind();
                    if(kind != fields::sponge::FieldEdgeDamping::Kind::Pml)
                        return;

                    auto const axis = acclib::boundary::exchangeAxis(exchangeMode);
                    if(axis >= spatialDims)
                        throw std::runtime_error("The used exchange results into an invalid selected axis.");
                    auto const edgeOffsetCells = queryEdgeOffsetCells(species, exchangeMode);
                    auto const isLowerSide = acclib::boundary::isLowerSide(exchangeMode);
                    auto& layerDamper = damperImpl.asMatchedLayerImpl();
                    auto const stepParameters = layerDamper.refreshStepParameters(currentStep);
                    auto const pmlWidth = static_cast<uint32_t>(
                        isLowerSide ? stepParameters.minBorderSize[axis]
                                  : stepParameters.maxBorderSize[axis]);
                    if(edgeOffsetCells >= pmlWidth)
                        return;

                    auto const tilecellAxisExtent = TileCellSize::toRuntimeVector()[axis];
                    auto const offsetFullTileCells = edgeOffsetCells / tilecellAxisExtent;
                    auto const pmlTileCells = (pmlWidth + tilecellAxisExtent - 1u) / tilecellAxisExtent;
                    auto const guardLayerTileCells = tilingDescription.getGuardingTileCells();
                    auto firstTileCell = guardLayerTileCells;
                    if(isLowerSide)
                        firstTileCell[axis] = guardLayerTileCells[axis] + offsetFullTileCells;
                    else
                        firstTileCell[axis]
                            = tilingDescription.getGridTileCells()[axis] - guardLayerTileCells[axis] - pmlTileCells;
                    auto numTileCells = tilingDescription.getGridTileCells() - 2 * guardLayerTileCells;
                    numTileCells[axis] = pmlTileCells - offsetFullTileCells;
                    auto const tilerFactory = acclib::IntervalTilerFactory<spatialDims>{firstTileCell, numTileCells};

                    auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    auto const localToGlobalShift
                        = gridPartition.getGlobalRegion().offset + gridPartition.getLocalRegion().offset;
                    detail::AttenuateWeightsInPml::parameters().axis = axis;
                    detail::AttenuateWeightsInPml::parameters().stepParameters = stepParameters;
                    detail::AttenuateWeightsInPml::parameters().localToGlobalShift = localToGlobalShift;
                    using TotalCellOffsetOp = manipulators::singlePtcl::OriginAwareFunctor<detail::AttenuateWeightsInPml>;
                    particles::manipulate<TotalCellOffsetOp, T_ParticleGroup>(currentStep, tilerFactory);
                }
            };

        }
    }
}
