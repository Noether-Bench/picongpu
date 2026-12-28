
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/differenceOps/DifferenceFunctor.hpp"
#include "plasmasim/fields/injectedFieldModule/DifferenceCoefficients.hpp"

#include <acclib/workerTeam/IndexSweep.hpp>

#include <cstdint>
#include <type_traits>


namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace detail
            {
                template<typename T_FunctorInjectedField, uint32_t T_componentIdx>
                using ComponentReadCheck
                    = std::void_t<decltype(alpaka::core::declval<T_FunctorInjectedField>()
                                               .template fieldComponentAt<T_componentIdx>(vecD_X::create(0.0_X)))>;


                template<typename T_FunctorInjectedField, uint32_t T_componentIdx, typename T_EnableCheck = void>
                struct ComponentReader
                {
                    HOST_DEVICE_INLINE auto operator()(T_FunctorInjectedField const& functor, vecD_X const& gridPositionCells) const
                    {
                        return functor(gridPositionCells)[T_componentIdx];
                    }
                };

                template<typename T_FunctorInjectedField, uint32_t T_componentIdx>
                struct ComponentReader<
                    T_FunctorInjectedField,
                    T_componentIdx,
                    ComponentReadCheck<T_FunctorInjectedField, T_componentIdx>>
                {
                    HOST_DEVICE_INLINE auto operator()(T_FunctorInjectedField const& functor, vecD_X const& gridPositionCells) const
                    {
                        return functor.template fieldComponentAt<T_componentIdx>(gridPositionCells);
                    }
                };


                //! positions, in cells of the injected field's grid, at which its two transverse components are sampled
                struct InjectedSamplePoints
                {
                    vecD_X component1;
                    vecD_X component2;
                };

                template<typename T_InjectedStencilOperator, typename T_FunctorInjectedField, uint32_t T_normalDim>
                struct StepFunctor
                {
                    HOST_INLINE StepFunctor(
                        scalar_X const currentStep,
                        scalar_X const orientValue,
                        scalar_X const curlFactor,
                        vec3_64 const& siFieldUnits)
                        : functorInjectedField(currentStep, siFieldUnits)
                        , direction(orientValue)
                        , baseWeight(getBaseWeight(curlFactor, orientValue))
                        , isLastLocalPatch(acclib::math::Vector<bool, spatialDims>::create(false))
                    {
                    }

                    HOST_DEVICE_INLINE StepFunctor(StepFunctor const&) = default;

                    template<typename T_DestFieldAccessor>
                    HOST_DEVICE_INLINE void operator()(
                        T_DestFieldAccessor outField,
                        acclib::NdVector<spatialDims> const& startGridIdx,
                        acclib::NdVector<spatialDims> const& targetGridIdx,
                        acclib::math::Vector<bool, 3u> const& isLastTargetCell) const
                    {
                        auto const sourceSurfaceIdx = getSourceSurfaceIdx(startGridIdx, targetGridIdx);
                        auto const injectedFieldOffsetBase = acclib::algorithms::precisionConvert::precisionConvert<scalar_X>(
                            sourceSurfaceIdx + gridIdxOffset);
                        InjectedSamplePoints const samplePoints{
                            injectedFieldOffsetBase + inCellOffset1,
                            injectedFieldOffsetBase + inCellOffset2};
                        int32_t const targetFieldOffset = targetGridIdx[T_normalDim] - sourceSurfaceIdx[T_normalDim];
                        outField(targetGridIdx) += getTargetFieldCorrection(targetFieldOffset, samplePoints, isLastTargetCell);
                    }

                    using DifferenceFunctor
                        = finiteDiff::DifferenceFunctor<typename T_InjectedStencilOperator::FiniteStencil, T_normalDim>;

                    using PmlWeights = DifferenceCoefficients<DifferenceFunctor, T_normalDim>;

                    using NumWeights = typename PmlWeights::Size;

                    PmlWeights const derivativeWeights;

                    static constexpr int32_t margin = acclib::math::CT::ElemAt<NumWeights, T_normalDim>::type::value;

                    T_FunctorInjectedField functorInjectedField;

                    scalar_X const direction;


                    scalar_X const baseWeight;

                    static constexpr uint32_t injectedComponent1 = (T_normalDim + 2) % 3;
                    static constexpr uint32_t injectedComponent2 = (T_normalDim + 1) % 3;

                    vecD_X inCellOffset1, inCellOffset2;


                    acclib::NdVector<spatialDims> gridIdxOffset;

                    static constexpr uint32_t axis = T_normalDim;

                    bool isTargetFieldTotal;

                    acclib::math::Vector<bool, spatialDims> isLastLocalPatch;

                private:
                    //! the cell on the injection surface the target cell takes its source values from: the target cell
                    //! in the transverse directions, the surface layer of the update region along the normal
                    HOST_DEVICE_INLINE static acclib::NdVector<spatialDims> getSourceSurfaceIdx(
                        acclib::NdVector<spatialDims> const& startGridIdx,
                        acclib::NdVector<spatialDims> const& targetGridIdx)
                    {
                        auto sourceSurfaceIdx = targetGridIdx;
                        sourceSurfaceIdx[T_normalDim] = startGridIdx[T_normalDim] + margin - 1;
                        return sourceSurfaceIdx;
                    }

                    //! +1 for injection along the positive normal direction, -1 otherwise
                    static auto getOrientationSign(scalar_X const direction)
                    {
                        return direction > 0.0_X ? 1.0_X : -1.0_X;
                    }

                    static auto getBaseWeight(scalar_X const curlFactor, scalar_X const direction)
                    {
                        auto const normalCellExtent = sim.scaledUnits.getCellExtent()[T_normalDim];
                        return curlFactor / normalCellExtent * getOrientationSign(direction);
                    }

                    template<uint32_t T_componentIdx>
                    HOST_DEVICE_INLINE auto getInjectedComponent(vecD_X const& gridPositionCells) const
                    {
                        return ComponentReader<T_FunctorInjectedField, T_componentIdx>{}(functorInjectedField, gridPositionCells);
                    }

                    //! derivative stencil of the injected component T_componentIdx around samplePoint, summed over the
                    //! layers of the update region from the target cell outwards
                    template<uint32_t T_componentIdx>
                    HOST_DEVICE_INLINE scalar_X sumInjectedStencil(
                        vecD_X const& samplePoint,
                        int32_t const targetFieldOffset,
                        scalar_X const initialInjectedOffset,
                        scalar_X const injectedIdxOffsetStep) const
                    {
                        constexpr auto axis1 = injectedComponent2;
                        constexpr auto axis2 = injectedComponent1;
                        constexpr int32_t tapsDir1 = acclib::math::CT::ElemAt<NumWeights, axis1>::type::value;
                        constexpr int32_t tapsDir2 = acclib::math::CT::ElemAt<NumWeights, axis2>::type::value;
                        auto const firstOffsetDir1 = static_cast<scalar_X>(1 - tapsDir1);
                        auto const firstOffsetDir2 = static_cast<scalar_X>(1 - tapsDir2);
                        scalar_X sum = 0.0_X;
                        auto injectedIdxOffset = vec3_X::create(0.0_X);
                        injectedIdxOffset[axis] = initialInjectedOffset;
                        for(int32_t axisOffset = math::abs(targetFieldOffset); axisOffset < margin; axisOffset++)
                        {
                            auto weightIdx = acclib::NdVector<3>::create(0);
                            weightIdx[axis] = axisOffset;
                            injectedIdxOffset[axis1] = firstOffsetDir1;
                            for(int32_t dir1Offset = 1 - tapsDir1; dir1Offset < tapsDir1; dir1Offset++)
                            {
                                weightIdx[axis1] = math::abs(dir1Offset);
                                injectedIdxOffset[axis2] = firstOffsetDir2;
                                for(int32_t dir2Offset = 1 - tapsDir2; dir2Offset < tapsDir2; dir2Offset++)
                                {
                                    weightIdx[axis2] = math::abs(dir2Offset);
                                    sum += derivativeWeights.at(weightIdx)
                                           * getInjectedComponent<T_componentIdx>(
                                               samplePoint + injectedIdxOffset.shrink<spatialDims>());
                                    injectedIdxOffset[axis2] += 1.0_X;
                                }
                                injectedIdxOffset[axis1] += 1.0_X;
                            }
                            injectedIdxOffset[axis] += injectedIdxOffsetStep;
                        }
                        return sum;
                    }

                    //! a target cell on the last layer of the local patch along the deciding axis takes no
                    //! contribution; which axis decides depends on whether the target field is the total one
                    HOST_DEVICE_INLINE bool isComponentUpdated(
                        acclib::math::Vector<bool, 3u> const& isLastTargetCell,
                        uint32_t const totalFieldAxis,
                        uint32_t const scatteredFieldAxis) const
                    {
                        return isTargetFieldTotal ? !isLastTargetCell[totalFieldAxis] : !isLastTargetCell[scatteredFieldAxis];
                    }

                    HOST_DEVICE_INLINE vec3_X getTargetFieldCorrection(
                        int32_t targetFieldOffset,
                        InjectedSamplePoints const& samplePoints,
                        acclib::math::Vector<bool, 3u> const& isLastTargetCell) const
                    {
                        auto result = vec3_X::create(0.0_X);
                        auto const initialInjectedOffset = getInitialInjectedOffset(targetFieldOffset);
                        auto const injectedIdxOffsetStep = getInjectedOffsetStep(targetFieldOffset);

                        constexpr auto axis1 = injectedComponent2;
                        constexpr auto axis2 = injectedComponent1;
                        bool const applyInjectedField1
                            = isComponentUpdated(isLastTargetCell, injectedComponent2, injectedComponent1);
                        bool const applyInjectedField2
                            = isComponentUpdated(isLastTargetCell, injectedComponent1, injectedComponent2);
                        if(applyInjectedField1)
                            result[axis1] = sumInjectedStencil<injectedComponent1>(
                                samplePoints.component1,
                                targetFieldOffset,
                                initialInjectedOffset,
                                injectedIdxOffsetStep);
                        if(applyInjectedField2)
                            result[axis2] = sumInjectedStencil<injectedComponent2>(
                                samplePoints.component2,
                                targetFieldOffset,
                                initialInjectedOffset,
                                injectedIdxOffsetStep);
                        result[axis1] *= baseWeight;
                        result[axis2] *= -baseWeight;
                        return result;
                    }

                    //! injection direction as seen from the target field: reversed when the target is the total field
                    HOST_DEVICE_INLINE scalar_X getSurfaceStepDirection() const
                    {
                        return isTargetFieldTotal ? -direction : direction;
                    }

                    HOST_DEVICE_INLINE scalar_X getInjectedOffsetStep(int32_t targetFieldOffset) const
                    {
                        if(targetFieldOffset == 0)
                            return getSurfaceStepDirection();
                        return targetFieldOffset < 0 ? 1.0_X : -1.0_X;
                    }

                    HOST_DEVICE_INLINE scalar_X getInitialInjectedOffset(int32_t targetFieldOffset) const
                    {
                        auto result = static_cast<scalar_X>(-targetFieldOffset);
                        bool const isBehindSurface = isTargetFieldTotal ? (targetFieldOffset * direction > 0)
                                                                        : (targetFieldOffset * direction < 0);
                        if(isBehindSurface)
                            result -= getSurfaceStepDirection();
                        return result;
                    }


                };

                template<typename T_CacheBlockLayout>
                struct ApplyInjectedFieldKernel
                {
                    template<typename T_Executor, typename T_StepFunctor, typename T_DestFieldAccessor>
                    HOST_DEVICE_INLINE void operator()(
                        T_Executor const& worker,
                        T_StepFunctor const& functor,
                        T_DestFieldAccessor outField,
                        NdVector<spatialDims> startGridIdx,
                        NdVector<spatialDims> stopGridIdx) const
                    {
                        constexpr uint32_t layerSize = acclib::math::CT::extentProd<T_CacheBlockLayout>::type::value;


                        NdVector<spatialDims> tilecellOffsetCells = worker.blockDomainIndexND() * TileCellSize::toRuntimeVector();

                        workerTeam::makeIndexSweep<layerSize>(worker)(
                            [&](int32_t const linearIdx)
                            {
                                auto cellIdxInTileCell = acclib::math::linearToNdCoords(T_CacheBlockLayout::toRuntimeVector(), linearIdx);

                                auto const targetGridIdx = startGridIdx + tilecellOffsetCells + cellIdxInTileCell;

                                bool isInside = true;
                                auto isLastTargetCell = acclib::math::Vector<bool, 3u>::create(false);
                                for(uint32_t d = 0; d < spatialDims; d++)
                                {
                                    isInside = isInside && (targetGridIdx[d] < stopGridIdx[d]);
                                    isLastTargetCell[d]
                                        = functor.isLastLocalPatch[d] && (targetGridIdx[d] == stopGridIdx[d] - 1);
                                }
                                if(isInside)
                                    functor(outField, startGridIdx, targetGridIdx, isLastTargetCell);
                            });
                    }
                };

            }
        }
    }
}
