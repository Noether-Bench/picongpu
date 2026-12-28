
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlSolver_iface.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/EmFieldSolver/subcycling/SubcycledSolver_iface.hpp"
#include "plasmasim/fields/StaggeredCell.hpp"
#include "plasmasim/fields/sponge/FieldEdgeDamping.hpp"
#include "plasmasim/fields/injectedFieldModule/Functors.hpp"
#include "plasmasim/fields/injectedFieldModule/FieldUpdater_kernel.hpp"
#include "plasmasim/fields/injectedFieldModule/profiles/profiles.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"
#include "plasmasim/traits/CurlTrait.hpp"

#include <acclib/mappings/kernel/AreaTiling.hpp>
#include <acclib/math/Vector.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/traits/InheritsTemplateOf.hpp>

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>


namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace detail
            {
                template<uint32_t T_normalDim>
                struct Parameters
                {
                    Parameters(TilingDesc const cellSetup) : cellSetup(cellSetup)
                    {
                    }

                    struct SurfaceBounds
                    {
                        acclib::NdVector<spatialDims> lower;
                        acclib::NdVector<spatialDims> upper;
                    };
                    SurfaceBounds surface;

                    scalar_X direction;

                    struct StepTiming
                    {
                        scalar_X sourceTime;
                        scalar_X timeDelta;
                    };
                    StepTiming timing;

                    TilingDesc const cellSetup;
                };

                template<typename T_StepFunctor>
                inline void validateStepRequirements(
                    T_StepFunctor const& fieldStepOp,
                    acclib::NdVector<spatialDims> const& startLocalUserIdx)
                {
                    ACCLIB_CASSERT_MSG(
                        _error_field_updater_does_not_support_injected_field_use_fdtd_solver,
                        acclib::traits::InheritsTemplateOf_t<emSchemes::CURLSTEP, FieldUpdater>::value
                            && (sizeof(T_StepFunctor*) != 0));

                    auto const exStagger = plasmasim::traits::FieldStagger<fields::StaggeredCell, ElectricField>{}()[0];
                    ACCLIB_VERIFY_MSG(
                        exStagger[0] == 0.5_X,
                        "incident field profile does not support the used Yee grid layout");

                    auto const axis = fieldStepOp.axis;
                    auto const margin = static_cast<int32_t>(fieldStepOp.margin);
                    auto const boundarySide = (fieldStepOp.direction > 0) ? 0 : 1;
                    auto const& sponge = fields::sponge::FieldEdgeDamping::get();
                    auto const absorberDepth = sponge.getWholeDomainThickness()(axis, boundarySide);
                    auto const minClearanceFromEdge = static_cast<int32_t>(absorberDepth + margin - 1);

                    auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    int32_t offset = 0;
                    if(boundarySide == 0)
                        offset = SURFACE_OFFSETS[axis][boundarySide];
                    else if(SURFACE_OFFSETS[axis][boundarySide] > 0)
                        offset = gridPartition.getGlobalRegion().size[axis] - SURFACE_OFFSETS[axis][boundarySide];
                    else
                        offset = -SURFACE_OFFSETS[axis][boundarySide];

                    auto const windowScrolling = WindowSlider::sharedInstance().isEnabled();
                    bool const skipClearanceCheck = ((axis == 1) && (boundarySide == 1) && windowScrolling);
                    if(skipClearanceCheck)
                        offset = minClearanceFromEdge;

                    if(offset < minClearanceFromEdge)
                        throw std::runtime_error(
                            "Incident field SURFACE_OFFSETS[" + std::to_string(axis) + "][" + std::to_string(boundarySide)
                            + "] is too close to the boundary for used field solver and sponge, must be at least "
                            + std::to_string(minClearanceFromEdge) + " cells away");

                    auto const localPatchSize = gridPartition.getLocalRegion().size[axis];
                    if((startLocalUserIdx[axis] + 1 < margin) || (startLocalUserIdx[axis] + margin > localPatchSize))
                        throw std::runtime_error(
                            "The Huygens surface for incident field generation is too close to a local domain border."
                            "Adjust SURFACE_OFFSETS or grid distribution over gpus.");
                }

                template<
                    typename T_TargetField,
                    typename T_InjectedField,
                    typename T_InjectedStencilOperator,
                    typename T_FunctorInjectedField,
                    uint32_t T_normalDim>
                inline void stepField(
                    Parameters<T_normalDim> const& parameters,
                    scalar_X const curlFactor,
                    bool transverseContiguousSurface)
                {
                    auto targetFieldPositions = plasmasim::traits::FieldStagger<fields::StaggeredCell, T_TargetField>{}();
                    bool isTargetFieldTotal = (targetFieldPositions[0][0] != 0.0_X);

                    auto startUserIdx = parameters.surface.lower + acclib::NdVector<spatialDims>::create(1);
                    if(!isTargetFieldTotal && (parameters.direction > 0))
                        startUserIdx[T_normalDim] -= 1;
                    auto stopUserIdx = parameters.surface.upper;

                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto const& injectedFieldModule = *dc.get<T_InjectedField>(T_InjectedField::getName());
                    using Functor = StepFunctor<T_InjectedStencilOperator, T_FunctorInjectedField, T_normalDim>;
                    auto functor = Functor{
                        parameters.timing.sourceTime,
                        parameters.direction,
                        curlFactor,
                        injectedFieldModule.getSiUnit()};

                    functor.isTargetFieldTotal = isTargetFieldTotal;

                    auto const& gridPartition = Environment<spatialDims>::get().GridPartition();

                    auto& decompCtrl = acclib::Environment<spatialDims>::get().DomainDecomposer();
                    auto const localPatchIdx = decompCtrl.getRankCoord();
                    auto const numLocalPatches = decompCtrl.getDeviceCounts();

                    NdVector<AXES3> const periodicFlags
                        = Environment<spatialDims>::get().CommunicatorHolder().getCommLink().getPeriodicFlags();

                    for(uint32_t d = 0u; d < spatialDims; ++d)
                    {
                        bool isNormalDirection = d == T_normalDim;

                        if(transverseContiguousSurface && periodicFlags[d] == 1 && !isNormalDirection)
                        {
                            startUserIdx[d] = 0;
                            stopUserIdx[d] = gridPartition.getGlobalRegion().offset[d] + gridPartition.getGlobalRegion().size[d];
                            functor.isLastLocalPatch[d] = false;
                        }
                        else
                        {
                            functor.isLastLocalPatch[d] = (localPatchIdx[d] == numLocalPatches[d] - 1);
                        }
                    }

                    constexpr int margin = Functor::margin;
                    constexpr int bandWidth = 2 * margin - 1;

                    if(parameters.direction > 0)
                    {
                        startUserIdx[T_normalDim] -= (margin - 1);
                        stopUserIdx[T_normalDim] = startUserIdx[T_normalDim] + bandWidth;
                    }
                    else
                    {
                        stopUserIdx[T_normalDim] += (margin - 1);
                        startUserIdx[T_normalDim] = stopUserIdx[T_normalDim] - bandWidth;
                    }

                    auto const worldOffset = gridPartition.getGlobalRegion().offset;
                    auto const ownedDomain = gridPartition.getLocalRegion();
                    auto const absoluteCellOffset = worldOffset + ownedDomain.offset;
                    using Index = acclib::NdVector<spatialDims>;
                    using SignedIndexVector = acclib::math::Vector<int, spatialDims>;
                    auto const startLocalUserIdx
                        = Index{math::max(SignedIndexVector{startUserIdx - absoluteCellOffset}, SignedIndexVector::create(0))};
                    auto const stopLocalUserIdx
                        = Index{math::min(SignedIndexVector{stopUserIdx - absoluteCellOffset}, SignedIndexVector{ownedDomain.size})};

                    bool hasCellsInLocalPatch = true;
                    for(uint32_t d = 0; d < spatialDims; d++)
                        hasCellsInLocalPatch
                            = hasCellsInLocalPatch && (startLocalUserIdx[d] < stopLocalUserIdx[d]);
                    if(!hasCellsInLocalPatch)
                        return;

                    constexpr int tilecellWidthAlongAxis
                        = acclib::math::CT::ElemAt<TileCellSize::vector_self, T_normalDim>::type::value;
                    constexpr int blockWidthAlongAxis = std::min(bandWidth, tilecellWidthAlongAxis);
                    using BlockSize = typename acclib::math::CT::SetComponentIfInRange<
                        typename TileCellSize::vector_self,
                        std::integral_constant<uint32_t, T_normalDim>,
                        std::integral_constant<int, blockWidthAlongAxis>>::type;
                    auto const tileCellSize = TileCellSize::toRuntimeVector();
                    auto const launchBlocks
                        = (stopLocalUserIdx - startLocalUserIdx + tileCellSize - Index::create(1)) / tileCellSize;

                    auto const tiler = acclib::makeAreaTiler<INNER + OUTER>(parameters.cellSetup);
                    auto guardDepthCells = tiler.getGuardingTileCells() * TileCellSize::toRuntimeVector();
                    auto startGridIdx = startLocalUserIdx + guardDepthCells;
                    auto stopGridIdx = stopLocalUserIdx + guardDepthCells;


                    functor.gridIdxOffset = absoluteCellOffset - guardDepthCells;

                    auto injectedFieldBaseOffset = vecD_X::create(0.0_X);
                    if(parameters.direction > 0)
                    {
                        if(isTargetFieldTotal)
                            injectedFieldBaseOffset[T_normalDim] = -1.0_X;
                        else
                            injectedFieldBaseOffset[T_normalDim] = 1.0_X;
                    }
                    auto injectedFieldPositions
                        = plasmasim::traits::FieldStagger<fields::StaggeredCell, T_InjectedField>{}();
                    functor.inCellOffset1 = injectedFieldBaseOffset + injectedFieldPositions[functor.injectedComponent1];
                    functor.inCellOffset2 = injectedFieldBaseOffset + injectedFieldPositions[functor.injectedComponent2];

                    validateStepRequirements(functor, startLocalUserIdx);

                    auto& fieldToUpdate = *dc.get<T_TargetField>(T_TargetField::getName());

                    ACCLIB_LOCKSTEP_KERNEL(ApplyInjectedFieldKernel<BlockSize>{})
                        .config(
                            launchBlocks,
                            BlockSize{})(functor, fieldToUpdate.getDeviceView(), startGridIdx, stopGridIdx);
                }

                template<
                    typename T_TargetField,
                    typename T_InjectedField,
                    typename T_StencilOperator,
                    typename T_FunctorInjectedField>
                struct FieldStepDispatcher
                {
                    template<uint32_t T_normalDim>
                    void operator()(
                        Parameters<T_normalDim> const& parameters,
                        scalar_X const curlFactor,
                        bool transverseContiguousSurface)
                    {
                        stepField<T_TargetField, T_InjectedField, T_StencilOperator, T_FunctorInjectedField>(
                            parameters,
                            curlFactor,
                            transverseContiguousSurface);
                    }
                };

                template<typename T_TargetField, typename T_InjectedField, typename T_StencilOperator>
                struct FieldStepDispatcher<T_TargetField, T_InjectedField, T_StencilOperator, NoOpFunctor>
                {
                    template<uint32_t T_normalDim>
                    void operator()(
                        Parameters<T_normalDim> const&  ,
                        scalar_X const  ,
                        bool  )
                    {
                    }
                };

                template<typename T_FunctorInjectedElectric>
                struct BFieldStepper
                {
                    template<typename T_StepSettings>
                    void operator()(T_StepSettings const& parameters, bool transverseContiguousSurface)
                    {
                        auto const curlFactor = -parameters.timing.timeDelta;
                        using TargetField = plasmasim::MagneticField;
                        using InjectedFieldSource = plasmasim::ElectricField;
                        using CrossDifference = plasmasim::traits::GetECurlOp<FieldUpdater>::type;
                        FieldStepDispatcher<TargetField, InjectedFieldSource, CrossDifference, T_FunctorInjectedElectric>{}(
                            parameters,
                            curlFactor,
                            transverseContiguousSurface);
                    }
                };

                template<typename T_FunctorInjectedB>
                struct EFieldStepper
                {
                    template<typename T_StepSettings>
                    void operator()(T_StepSettings const& parameters, bool transverseContiguousSurface)
                    {
                        constexpr auto c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();
                        auto const curlFactor = parameters.timing.timeDelta * c2;
                        using TargetField = plasmasim::ElectricField;
                        using InjectedFieldSource = plasmasim::MagneticField;
                        using CrossDifference = plasmasim::traits::GetBCurlOp<FieldUpdater>::type;
                        FieldStepDispatcher<TargetField, InjectedFieldSource, CrossDifference, T_FunctorInjectedB>{}(
                            parameters,
                            curlFactor,
                            transverseContiguousSurface);
                    }
                };

            }

            class FieldUpdater
            {
            public:
                FieldUpdater(TilingDesc const cellSetup) : cellSetup(cellSetup)
                {
                    auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                    auto const wholeDomainCells = gridPartition.getGlobalRegion().size;
                    for(uint32_t axis = 0u; axis < spatialDims; ++axis)
                    {
                        lowerEdge[axis] = SURFACE_OFFSETS[axis][0];
                        if(SURFACE_OFFSETS[axis][1] > 0)
                            upperEdge[axis] = SURFACE_OFFSETS[axis][1];
                        else
                            upperEdge[axis] = wholeDomainCells[axis] + SURFACE_OFFSETS[axis][1];
                    }
                    validateSurfacePlacement();
                }

                void stepE(scalar_X const sourceTime)
                {
                    stepE<0, XLowerProfiles, XUpperProfiles>(sourceTime);
                    stepE<1, YLowerProfiles, YUpperProfiles>(sourceTime);
                    stepE<2, ZLowerProfiles, ZUpperProfiles>(sourceTime);
                }

                void stepBPass(scalar_X const sourceTime)
                {
                    stepBPass<0, XLowerProfiles, XUpperProfiles>(sourceTime);
                    stepBPass<1, YLowerProfiles, YUpperProfiles>(sourceTime);
                    stepBPass<2, ZLowerProfiles, ZUpperProfiles>(sourceTime);
                }

            private:
                static bool isEnabled()
                {
                    using Disabled = acclib::MakeList_t<profiles::None>;
                    auto const isActiveX
                        = !(std::is_same_v<XLowerProfiles, Disabled> && std::is_same_v<XUpperProfiles, Disabled>);
                    auto const isActiveY
                        = !(std::is_same_v<YLowerProfiles, Disabled> && std::is_same_v<YUpperProfiles, Disabled>);
                    auto const isActiveZ
                        = !(std::is_same_v<ZLowerProfiles, Disabled> && std::is_same_v<ZUpperProfiles, Disabled>);
                    return isActiveX || isActiveY || isActiveZ;
                }

                void validateSurfacePlacement() const
                {
                    if(!isEnabled())
                        return;

                    static bool validationDone = false;
                    if(validationDone)
                        return;
                    validationDone = true;
                    bool isLogRank = (Environment<spatialDims>::get().DomainDecomposer().getRankInWorld() == 0);
                    if(isLogRank)
                    {
                        auto const windowScrolling = WindowSlider::sharedInstance().isEnabled();
                        auto const& gridPartition = Environment<spatialDims>::get().GridPartition();
                        auto const wholeDomainCells = gridPartition.getGlobalRegion().size;
                        for(uint32_t axis = 0; axis < spatialDims; axis++)
                        {
                            if(lowerEdge[axis] < 0)
                                log<codeLog::MODEL_EVENTS>(
                                    "Warning: Huygens surface at Min border is located outside of simulation extentProd, "
                                    "no incident field will be generated at the external part of the surface\n");
                            bool const skipUpperCheck = ((axis == 1) && windowScrolling);
                            if(!skipUpperCheck && (upperEdge[axis] >= wholeDomainCells[axis]))
                                log<codeLog::MODEL_EVENTS>(
                                    "Warning: Huygens surface at Max border is located outside of simulation extentProd, "
                                    "no incident field will be generated at the external part of the surface\n");
                            if(upperEdge[axis] - lowerEdge[axis] < 2)
                            {
                                log<codeLog::MODEL_EVENTS>(
                                    "Warning: extentProd bounded by the Huygens surface is zero, no incident "
                                    "field will be generated\n");
                                break;
                            }
                        }
                    }
                }

                template<uint32_t T_normalDim>
                detail::Parameters<T_normalDim> makeLowerSideParameters(
                    scalar_X const sourceTime,
                    scalar_X const timeDelta) const
                {
                    auto parameters = detail::Parameters<T_normalDim>{cellSetup};
                    parameters.surface.lower = lowerEdge;
                    parameters.surface.upper = upperEdge;
                    parameters.direction = 1.0_X;
                    parameters.timing.sourceTime = sourceTime;
                    parameters.timing.timeDelta = timeDelta;
                    return parameters;
                }

                template<uint32_t T_normalDim, typename T_LowerProfiles, typename T_UpperProfiles>
                void stepE(scalar_X const sourceTime)
                {
                    auto parameters = makeLowerSideParameters<T_normalDim>(sourceTime, emSchemes::getTimeIncrement());
                    meta::IndexSweep<T_LowerProfiles, EProfileApplier<boost::mpl::_1>> applyLowerProfiles;
                    applyLowerProfiles(parameters);
                    parameters.direction = -1.0_X;
                    meta::IndexSweep<T_UpperProfiles, EProfileApplier<boost::mpl::_1>> applyUpperProfiles;
                    applyUpperProfiles(parameters);
                }

                template<typename T_UserProfile>
                struct EProfileApplier
                {
                    template<typename T_StepSettings>
                    HOST_INLINE void operator()(T_StepSettings const& parameters) const
                    {
                        using Functor = traits::detail::FunctorInjectedB<T_UserProfile>;
                        using Update = typename detail::EFieldStepper<Functor>;
                        constexpr bool spanTransverseSurface
                            = profiles::periodicTransverseSurfaceContiguous<T_UserProfile>;
                        Update{}(parameters, spanTransverseSurface);
                    }
                };

                template<uint32_t T_normalDim, typename T_LowerProfiles, typename T_UpperProfiles>
                void stepBPass(scalar_X const sourceTime)
                {
                    auto parameters = makeLowerSideParameters<T_normalDim>(sourceTime, 0.5_X * emSchemes::getTimeIncrement());
                    meta::IndexSweep<T_LowerProfiles, BProfileApplier<boost::mpl::_1>> applyLowerProfiles;
                    applyLowerProfiles(parameters);
                    parameters.direction = -1.0_X;
                    meta::IndexSweep<T_UpperProfiles, BProfileApplier<boost::mpl::_1>> applyUpperProfiles;
                    applyUpperProfiles(parameters);
                }

                template<typename T_UserProfile>
                struct BProfileApplier
                {
                    template<typename T_StepSettings>
                    HOST_INLINE void operator()(T_StepSettings const& parameters) const
                    {
                        using Functor = traits::detail::FunctorInjectedE<T_UserProfile>;
                        using Update = typename detail::BFieldStepper<Functor>;
                        constexpr bool spanTransverseSurface
                            = profiles::periodicTransverseSurfaceContiguous<T_UserProfile>;
                        Update{}(parameters, spanTransverseSurface);
                    }
                };


                using XLowerProfiles = acclib::MakeList_t<XLow>;
                using XUpperProfiles = acclib::MakeList_t<XHigh>;
                using YLowerProfiles = acclib::MakeList_t<YLow>;
                using YUpperProfiles = acclib::MakeList_t<YHigh>;
                using ZLowerProfiles = acclib::MakeList_t<std::conditional_t<spatialDims == 3, ZLow, profiles::None>>;
                using ZUpperProfiles = acclib::MakeList_t<std::conditional_t<spatialDims == 3, ZHigh, profiles::None>>;


                acclib::NdVector<spatialDims> lowerEdge;
                acclib::NdVector<spatialDims> upperEdge;

                TilingDesc const cellSetup;
            };

        }
    }
}
