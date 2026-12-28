
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/sponge/AbsorberBase.hpp"
#include "plasmasim/fields/sponge/param.hpp"
#include "plasmasim/fields/sponge/pml/Field.hpp"
#include "plasmasim/fields/sponge/pml/Parameters.hpp"
#include "plasmasim/fields/sponge/pml/Pml_update.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <cstdint>
#include <string>

namespace plasmasim
{
    namespace fields
    {
        namespace sponge
        {
            namespace pml
            {
                class MatchedLayerImpl : public AbsorberBase
                {
                public:
                    MatchedLayerImpl(TilingDesc const cellSetup) : AbsorberBase(FieldEdgeDamping::Kind::Pml, cellSetup)
                    {
                        loadCoefficients();
                        DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                        splitFieldE = std::make_shared<pml::ElectricField>(cellSetup, getWholeDomainThickness());
                        splitFieldB = std::make_shared<pml::MagneticField>(cellSetup, getWholeDomainThickness());
                        dc.share(splitFieldE);
                        dc.share(splitFieldB);
                    }

                    template<typename T_BCurlOp>
                    EStepOp<T_BCurlOp> getEStepUpdater(scalar_X const currentStep)
                    {
                        auto const stepParameters = refreshStepParameters(currentStep);
                        return EStepOp<T_BCurlOp>{splitFieldE->getDeviceSlabStackView(), stepParameters};
                    }

                    template<typename T_ECurlOp>
                    BHalfStepOp<T_ECurlOp> getBHalfStepUpdater(
                        scalar_X const currentStep,
                        SplitFieldUpdate const splitFieldUpdate)
                    {
                        auto const stepParameters = refreshStepParameters(currentStep);
                        return BHalfStepOp<T_ECurlOp>{
                            splitFieldB->getDeviceSlabStackView(),
                            stepParameters,
                            splitFieldUpdate};
                    }

                    void refreshSlabViews(scalar_X const currentStep)
                    {
                        applyViewBounds(getRankThickness(currentStep));
                    }

                    LocalPmlConfig refreshStepParameters(scalar_X const currentStep)
                    {
                        LayerDepths rankThickness = getRankThickness(currentStep);
                        applyViewBounds(rankThickness);
                        return LocalPmlConfig(
                            parameters,
                            rankThickness,
                            cellSetup.getGridTileCells() * TileCellSize::toRuntimeVector(),
                            cellSetup.getGuardingTileCells() * TileCellSize::toRuntimeVector());
                    }

                private:
                    void loadCoefficients()
                    {
                        parameters.sigmaKappaExponent = SIGMA_KAPPA_EXPONENT;
                        parameters.alphaExponent = ALPHA_EXPONENT;
                        for(uint32_t dim = 0u; dim < spatialDims; dim++)
                        {
                            parameters.normalizedSigmaPeak[dim] = SCALED_SIGMA_MAX[dim];
                            parameters.kappaPeak[dim] = KAPPA_PEAK[dim];
                            parameters.normalizedAlphaPeak[dim] = SCALED_ALPHA_MAX[dim];
                        }
                    }

                    LayerDepths getRankThickness(scalar_X const currentStep) const
                    {
                        auto& windowRef = WindowSlider::sharedInstance();
                        auto const exchangeCount = ExchangeCount<spatialDims>::value;
                        auto const neighbourMask
                            = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                        LayerDepths rankThickness = getWholeDomainThickness();
                        for(uint32_t exchange = 1u; exchange < exchangeCount; ++exchange)
                        {
                            if(X_GROUP_START % exchange != 0)
                                continue;

                            uint32_t axis = 0;
                            if(exchange >= Y_GROUP_START && exchange <= TOP)
                                axis = 1;
                            if(exchange >= Z_GROUP_START)
                                axis = 2;
                            uint32_t direction = exchange % 2;

                            bool hasAdjacentRank = neighbourMask.isBitSet(exchange);
                            if(hasAdjacentRank)
                                rankThickness(axis, direction) = 0;

                            if(windowRef.isSlideActive(static_cast<uint32_t>(currentStep))
                               && exchange == Y_GROUP_START)
                                rankThickness(axis, direction) = 0;
                        }
                        return rankThickness;
                    }

                    void applyViewBounds(LayerDepths const& rankThickness)
                    {
                        checkRankThickness(rankThickness);
                        splitFieldE->assignSlabViews(rankThickness);
                        splitFieldB->assignSlabViews(rankThickness);
                    }

                    void checkRankThickness(LayerDepths const rankThickness) const
                    {
                        auto const ownedDomain = Environment<spatialDims>::get().GridPartition().getLocalRegion();
                        auto const rankPmlExtent
                            = rankThickness.getLowBorder() + rankThickness.getHighBorder();
                        auto pmlFitsRank = true;
                        for(uint32_t dim = 0u; dim < spatialDims; dim++)
                            if(rankPmlExtent[dim] > ownedDomain.size[dim])
                                pmlFitsRank = false;
                        if(!pmlFitsRank)
                            throw std::out_of_range("Requested PML size exceeds the local domain");
                    }

                    Parameters parameters;

                    std::shared_ptr<pml::ElectricField> splitFieldE;
                    std::shared_ptr<pml::MagneticField> splitFieldB;
                };

            }
        }
    }
}
