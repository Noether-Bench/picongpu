
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/EmFieldSolver/curlUpdate/CurlStencilApply.hpp"
#include "plasmasim/fields/EmFieldSolver/GetTimeIncrement.hpp"
#include "plasmasim/fields/sponge/pml/Parameters.hpp"

#include <acclib/algorithms/math/precision/FloatingPointQueries.hpp>
#include <acclib/math/operation.hpp>
#include <acclib/memory/boxes/CachedAccessor.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                struct LocalPmlConfig : public Parameters
                {
                    vecD_X minBorderSize;
                    vecD_X maxBorderSize;


                    NdVector<spatialDims> domainCellExtent;

                    NdVector<spatialDims> guardDepthCells;

                    LocalPmlConfig()
                        : Parameters()
                        , minBorderSize(vecD_X::create(0.0_X))
                        , maxBorderSize(vecD_X::create(0.0_X))
                        , domainCellExtent(NdVector<spatialDims>::create(0))
                        , guardDepthCells(NdVector<spatialDims>::create(0))
                    {
                    }

                    LocalPmlConfig(
                        Parameters const parameters,
                        LayerDepths const rankThickness,
                        NdVector<spatialDims> const domainCellExtent,
                        NdVector<spatialDims> const guardDepthCells)
                        : Parameters(parameters)
                        , minBorderSize(precisionConvert<scalar_X>(rankThickness.getLowBorder()))
                        , maxBorderSize(precisionConvert<scalar_X>(rankThickness.getHighBorder()))
                        , domainCellExtent(domainCellExtent)
                        , guardDepthCells(guardDepthCells)
                    {
                    }
                };

                namespace detail
                {
                    struct AxisLayerExtent
                    {
                        scalar_X lowCells;
                        scalar_X highCells;
                        uint32_t domainCells;
                        uint32_t guardDepth;
                    };

                    DEVICE_INLINE AxisLayerExtent axisLayerExtent(LocalPmlConfig const& parameters, uint32_t const axis)
                    {
                        AxisLayerExtent extent;
                        extent.lowCells = parameters.minBorderSize[axis];
                        extent.highCells = parameters.maxBorderSize[axis];
                        extent.domainCells = parameters.domainCellExtent[axis];
                        extent.guardDepth = parameters.guardDepthCells[axis];
                        return extent;
                    }

                    DEVICE_INLINE scalar_X depthFraction(AxisLayerExtent const& extent, scalar_X const tileCellCoord)
                    {
                        auto const interiorIdx = tileCellCoord - extent.guardDepth;
                        if(interiorIdx < extent.lowCells)
                            return (extent.lowCells - interiorIdx) / extent.lowCells;
                        auto const highLayerBegin = extent.domainCells - 2 * extent.guardDepth - extent.highCells;
                        return interiorIdx > highLayerBegin ? (interiorIdx - highLayerBegin) / extent.highCells : 0._X;
                    }

                    struct AbsorptionProfile
                    {
                        vec3_X sigma;

                        vec3_X stretchFactor;

                        vec3_X alpha;
                    };

                    DEVICE_INLINE auto sigmaKappaGrading(LocalPmlConfig const& parameters, scalar_X const depthRatio)
                    {
                        return math::pow(depthRatio, parameters.sigmaKappaExponent);
                    }

                    DEVICE_INLINE void gradeAxis(
                        AbsorptionProfile& profile,
                        LocalPmlConfig const& parameters,
                        uint32_t const dim,
                        scalar_X const depthRatio)
                    {
                        auto const sigmaKappaGradingFactor = sigmaKappaGrading(parameters, depthRatio);
                        profile.sigma[dim] = parameters.normalizedSigmaPeak[dim] * sigmaKappaGradingFactor;
                        profile.stretchFactor[dim] = 1._X + (parameters.kappaPeak[dim] - 1._X) * sigmaKappaGradingFactor;
                        auto const alphaGradingFactor = math::pow(1._X - depthRatio, parameters.alphaExponent);
                        profile.alpha[dim] = parameters.normalizedAlphaPeak[dim] * alphaGradingFactor;
                    }

                    DEVICE_INLINE AbsorptionProfile
                    absorptionProfileAt(vecD_X const tileCellCoord, LocalPmlConfig const parameters)
                    {
                        AbsorptionProfile profile;
                        profile.sigma = vec3_X::create(0._X);
                        profile.stretchFactor = vec3_X::create(1._X);
                        profile.alpha = vec3_X::create(0._X);
                        auto depthRatio = vecD_X::create(0._X);
                        for(uint32_t dim = 0u; dim < spatialDims; dim++)
                            depthRatio[dim] = depthFraction(axisLayerExtent(parameters, dim), tileCellCoord[dim]);
                        for(uint32_t dim = 0u; dim < spatialDims; dim++)
                            if(depthRatio[dim] != 0._X)
                                gradeAxis(profile, parameters, dim, depthRatio[dim]);
                        return profile;
                    }

                    DEVICE_INLINE scalar_X
                    sigmaAt(LocalPmlConfig const& parameters, uint32_t const axis, scalar_X const& tileCellCoord)
                    {
                        auto const depthRatio = detail::depthFraction(
                            axisLayerExtent(parameters, axis),
                            tileCellCoord + parameters.guardDepthCells[axis]);
                        return depthRatio != 0._X
                                   ? parameters.normalizedSigmaPeak[axis] * sigmaKappaGrading(parameters, depthRatio)
                                   : 0._X;
                    }

                    struct PmlWeights
                    {
                        vec3_X stretchFactor;

                        vec3_X b;

                        vec3_X c;
                    };

                    DEVICE_INLINE vec3_X splitFieldCoupling(AbsorptionProfile const& profile, vec3_X const& b)
                    {
                        vec3_X c;
                        for(uint32_t dim = 0u; dim < 3; dim++)
                        {
                            auto const denominator = profile.stretchFactor[dim]
                                                     * (profile.sigma[dim] + profile.alpha[dim] * profile.stretchFactor[dim]);
                            c[dim] = denominator ? profile.sigma[dim] * (b[dim] - 1.0_X) / denominator : 0._X;
                        }
                        return c;
                    }

                    DEVICE_INLINE PmlWeights
                    getWeights(vecD_X const tileCellCoord, LocalPmlConfig const parameters, scalar_X const dt)
                    {
                        auto const profile = absorptionProfileAt(tileCellCoord, parameters);
                        PmlWeights pmlFactors;
                        pmlFactors.stretchFactor = profile.stretchFactor;

                        pmlFactors.b = math::exp(-(profile.sigma / pmlFactors.stretchFactor + profile.alpha) * dt);
                        pmlFactors.c = splitFieldCoupling(profile, pmlFactors.b);
                        return pmlFactors;
                    }

                    DEVICE_INLINE bool isInLayer(vec3_X const& damping)
                    {
                        return damping.componentProduct() != 1.0_X;
                    }

                    template<typename T_SplitField, typename T_Difference>
                    DEVICE_INLINE void advanceSplitField(
                        T_SplitField& splitField,
                        PmlWeights const& pmlFactors,
                        T_Difference const& diffAlongX,
                        T_Difference const& diffAlongY,
                        T_Difference const& diffAlongZ)
                    {
                        splitField.yx = pmlFactors.b.x() * splitField.yx + pmlFactors.c.x() * diffAlongX.z();
                        splitField.zx = pmlFactors.b.x() * splitField.zx + pmlFactors.c.x() * diffAlongX.y();
                        splitField.xy = pmlFactors.b.y() * splitField.xy + pmlFactors.c.y() * diffAlongY.z();
                        splitField.zy = pmlFactors.b.y() * splitField.zy + pmlFactors.c.y() * diffAlongY.x();
                        splitField.xz = pmlFactors.b.z() * splitField.xz + pmlFactors.c.z() * diffAlongZ.y();
                        splitField.yz = pmlFactors.b.z() * splitField.yz + pmlFactors.c.z() * diffAlongZ.x();
                    }

                    template<typename T_Diff, typename T_Split>
                    DEVICE_INLINE auto stretchedCurlTerm(
                        T_Diff const plusDiff,
                        scalar_X const plusStretch,
                        T_Diff const minusDiff,
                        scalar_X const minusStretch,
                        T_Split const plusSplit,
                        T_Split const minusSplit)
                    {
                        return plusDiff / plusStretch - minusDiff / minusStretch + plusSplit - minusSplit;
                    }

                    struct ClippedPath
                    {
                        scalar_X begin;
                        scalar_X end;
                    };

                    DEVICE_INLINE ClippedPath clipToLayer(
                        scalar_X const startPos,
                        scalar_X const stopPos,
                        scalar_X const lowLayerEnd,
                        scalar_X const highLayerBegin)
                    {
                        ClippedPath path;
                        path.begin = startPos;
                        path.end = stopPos;
                        if((stopPos < lowLayerEnd) && (startPos >= lowLayerEnd))
                            path.begin = lowLayerEnd;
                        if((startPos < lowLayerEnd) && (stopPos >= lowLayerEnd))
                            path.end = lowLayerEnd;
                        if((stopPos > highLayerBegin) && (startPos <= highLayerBegin))
                            path.begin = highLayerBegin;
                        if((startPos > highLayerBegin) && (stopPos <= highLayerBegin))
                            path.end = highLayerBegin;
                        return path;
                    }
                }

                DEVICE_INLINE scalar_X sigmaIntegral(
                    LocalPmlConfig const& parameters,
                    uint32_t const axis,
                    scalar_X const startPos,
                    scalar_X const stopPos,
                    scalar_X const timeSpan)
                {
                    auto const vel = (stopPos - startPos) / timeSpan;

                    constexpr auto eps = 1e-5;
                    if(math::abs(vel) < eps * sim.scaledUnits.getCellExtent()[axis])
                    {
                        auto const beginSigma = detail::sigmaAt(parameters, axis, startPos);
                        auto const endSigma = detail::sigmaAt(parameters, axis, stopPos);
                        return timeSpan * 0.5_X * (beginSigma + endSigma);
                    }

                    auto const minLayerEndPos = static_cast<scalar_X>(parameters.minBorderSize[axis]);
                    auto const maxLayerBeginPos = static_cast<scalar_X>(
                        parameters.domainCellExtent[axis] - 2 * parameters.guardDepthCells[axis]
                        - parameters.maxBorderSize[axis]);
                    auto const path = detail::clipToLayer(startPos, stopPos, minLayerEndPos, maxLayerBeginPos);
                    auto const clippedTimeSpan = (path.end - path.begin) / vel;

                    auto const depthFactor = path.begin >= maxLayerBeginPos ? path.begin - maxLayerBeginPos
                                             : path.begin <= minLayerEndPos ? path.begin - minLayerEndPos
                                                                            : 0.0_X;
                    auto const beginSigma = detail::sigmaAt(parameters, axis, path.begin);
                    auto const endSigma = detail::sigmaAt(parameters, axis, path.end);
                    return (endSigma * clippedTimeSpan + (endSigma - beginSigma) * depthFactor / vel)
                           / (parameters.sigmaKappaExponent + 1.0_X);
                }

                template<typename T_BCurlOp>
                class EStepOp : public emSchemes::curlStep::StencilOp<T_BCurlOp>
                {
                public:
                    EStepOp(SlabStackHandle pmlAuxE, LocalPmlConfig const parameters)
                        : pmlAuxE(pmlAuxE)
                        , parameters(parameters)
                    {
                    }

                    EStepOp(EStepOp const&) = default;

                    template<typename T_BView, typename T_EView>
                    DEVICE_INLINE void operator()(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_BView const bView,
                        T_EView eView)
                    {
                        constexpr auto c2 = sim.scaledUnits.getLightVelocity() * sim.scaledUnits.getLightVelocity();
                        constexpr auto dt = emSchemes::getTimeIncrement();
                        auto const cellCoord = precisionConvert<scalar_X>(ndCellIndex);
                        auto const pmlFactors = detail::getWeights(cellCoord, parameters, dt);

                        if(!detail::isInLayer(pmlFactors.b))
                        {
                            eView() += curl(bView) * c2 * dt;
                            return;
                        }
                        stepInLayer(ndCellIndex, bView, eView, pmlFactors, c2 * dt);
                    }

                private:
                    template<typename T_BView, typename T_EView>
                    DEVICE_INLINE void stepInLayer(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_BView const bView,
                        T_EView eView,
                        detail::PmlWeights const& pmlFactors,
                        auto const layerRate)
                    {
                        auto const xDerivOfB = curl.xDifference(bView);
                        auto const yDerivOfB = curl.yDifference(bView);
                        auto const zDerivOfB = curl.zDifference(bView);
                        auto& splitFieldE = pmlAuxE(ndCellIndex);
                        detail::advanceSplitField(splitFieldE, pmlFactors, xDerivOfB, yDerivOfB, zDerivOfB);

                        eView().x()
                            += layerRate
                               * detail::stretchedCurlTerm(
                                   yDerivOfB.z(),
                                   pmlFactors.stretchFactor.y(),
                                   zDerivOfB.y(),
                                   pmlFactors.stretchFactor.z(),
                                   splitFieldE.xy,
                                   splitFieldE.xz);
                        eView().y()
                            += layerRate
                               * detail::stretchedCurlTerm(
                                   zDerivOfB.x(),
                                   pmlFactors.stretchFactor.z(),
                                   xDerivOfB.z(),
                                   pmlFactors.stretchFactor.x(),
                                   splitFieldE.yz,
                                   splitFieldE.yx);
                        eView().z()
                            += layerRate
                               * detail::stretchedCurlTerm(
                                   xDerivOfB.y(),
                                   pmlFactors.stretchFactor.x(),
                                   yDerivOfB.x(),
                                   pmlFactors.stretchFactor.y(),
                                   splitFieldE.zx,
                                   splitFieldE.zy);
                    }

                    SlabStackHandle pmlAuxE;
                    LocalPmlConfig const parameters;
                    T_BCurlOp const curl = T_BCurlOp{};
                };

                enum class SplitFieldUpdate : uint8_t
                {
                    Advance,
                    Hold
                };

                template<typename T_ECurlOp>
                class BHalfStepOp : public emSchemes::curlStep::StencilOp<T_ECurlOp>
                {
                public:
                    BHalfStepOp(
                        SlabStackHandle pmlAuxB,
                        LocalPmlConfig const parameters,
                        SplitFieldUpdate const splitFieldUpdate)
                        : pmlAuxB(pmlAuxB)
                        , parameters(parameters)
                        , splitFieldUpdate(splitFieldUpdate)
                    {
                    }

                    BHalfStepOp(BHalfStepOp const&) = default;

                    template<typename T_EView, typename T_BView>
                    DEVICE_INLINE void operator()(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_EView const eView,
                        T_BView bView)
                    {
                        constexpr auto dt = emSchemes::getTimeIncrement();
                        constexpr auto halfTimeStep = 0.5_X * dt;

                        auto const cellCoord = vecD_X::create(0.5_X) + precisionConvert<scalar_X>(ndCellIndex);
                        auto const pmlFactors = detail::getWeights(cellCoord, parameters, dt);

                        if(detail::isInLayer(pmlFactors.b))
                            stepInLayer(ndCellIndex, eView, bView, pmlFactors, halfTimeStep);
                        else
                            bView() -= curl(eView) * halfTimeStep;
                    }

                private:
                    template<typename T_EView, typename T_BView>
                    DEVICE_INLINE void stepInLayer(
                        acclib::NdVector<spatialDims> const& ndCellIndex,
                        T_EView const eView,
                        T_BView bView,
                        detail::PmlWeights const& pmlFactors,
                        auto const halfTimeStep)
                    {
                        auto const xDerivOfE = curl.xDifference(eView);
                        auto const yDerivOfE = curl.yDifference(eView);
                        auto const zDerivOfE = curl.zDifference(eView);
                        auto& splitFieldB = pmlAuxB(ndCellIndex);
                        if(splitFieldUpdate == SplitFieldUpdate::Advance)
                            detail::advanceSplitField(splitFieldB, pmlFactors, xDerivOfE, yDerivOfE, zDerivOfE);

                        bView().x()
                            += halfTimeStep
                               * detail::stretchedCurlTerm(
                                   zDerivOfE.y(),
                                   pmlFactors.stretchFactor.z(),
                                   yDerivOfE.z(),
                                   pmlFactors.stretchFactor.y(),
                                   splitFieldB.xz,
                                   splitFieldB.xy);
                        bView().y()
                            += halfTimeStep
                               * detail::stretchedCurlTerm(
                                   xDerivOfE.z(),
                                   pmlFactors.stretchFactor.x(),
                                   zDerivOfE.x(),
                                   pmlFactors.stretchFactor.z(),
                                   splitFieldB.yx,
                                   splitFieldB.yz);
                        bView().z()
                            += halfTimeStep
                               * detail::stretchedCurlTerm(
                                   yDerivOfE.x(),
                                   pmlFactors.stretchFactor.y(),
                                   xDerivOfE.y(),
                                   pmlFactors.stretchFactor.x(),
                                   splitFieldB.zy,
                                   splitFieldB.zx);
                    }

                    SlabStackHandle pmlAuxB;
                    LocalPmlConfig const parameters;
                    SplitFieldUpdate const splitFieldUpdate;
                    T_ECurlOp const curl = T_ECurlOp{};
                };

            }
        }
    }
}
