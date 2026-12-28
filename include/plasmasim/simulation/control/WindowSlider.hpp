
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/simulation/control/DomainSlice.hpp"
#include "plasmasim/dimless/precision_scaled.hpp"

#include <acclib/types.hpp>

#include <cstdint>

namespace plasmasim
{
    using namespace acclib;

    class WindowSlider
    {
    private:
        WindowSlider() = default;

        WindowSlider(WindowSlider& cc) = delete;

        struct WindowSlideSetup
        {
            struct SlideGeometry
            {
                uint32_t cellsPerRank;
                scalar_64 cellExtent;
                scalar_64 shiftPerStep;
            };
            SlideGeometry geometry;

            struct ProbeSchedule
            {
                int64_t startCell;
                uint32_t initialDomainExitStep;
                int32_t firstShiftStep;
            };
            ProbeSchedule probe;

            WindowSlideSetup(scalar_64 slideTriggerPoint)
            {
                GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();

                auto const slideSpeed = static_cast<scalar_64>(sim.scaledUnits.getLightVelocity());

                geometry.cellsPerRank = gridPartition.getLocalRegion().size[slideAxis];

                uint32_t const globalSlideExtent
                    = gridPartition.getGlobalRegion().size[slideAxis] - geometry.cellsPerRank;

                geometry.cellExtent = static_cast<scalar_64>(sim.scaledUnits.getCellExtent()[slideAxis]);

                geometry.shiftPerStep = slideSpeed * static_cast<scalar_64>(sim.scaledUnits.getStepSize());

                probe.startCell = math::ceil(
                    static_cast<scalar_64>(globalSlideExtent) * (static_cast<scalar_64>(1.0) - slideTriggerPoint));

                probe.initialDomainExitStep = static_cast<uint32_t>(math::ceil(
                                     (static_cast<scalar_64>(gridPartition.getGlobalRegion().size[slideAxis])
                                      - static_cast<scalar_64>(probe.startCell))
                                     * geometry.cellExtent / geometry.shiftPerStep))
                                 - 1;

                auto const distanceToFirstShift = (static_cast<scalar_64>(globalSlideExtent)
                                             - static_cast<scalar_64>(probe.startCell))
                                            * geometry.cellExtent;
                probe.firstShiftStep = static_cast<int32_t>(math::ceil(distanceToFirstShift / geometry.shiftPerStep)) - 1;
            }
        };

        WindowSlideSetup const& fetchCachedSetup()
        {
            if(!cachedSlideSetup)
            {
                cachedSlideSetup = WindowSlideSetup(slideTriggerPoint);
            }
            return *cachedSlideSetup;
        }

        void querySlideState(uint32_t currentStep, bool* slideThisStep, scalar_64* firstLocalOffset)
        {
            if(slideThisStep)
                *slideThisStep = false;
            if(firstLocalOffset)
                *firstLocalOffset = 0;

            if(!slideEnabled)
                return;

            auto const& constants = fetchCachedSetup();

            auto const unclampedStep = currentStep;
            if(currentStep > stopSlidingStep)
                currentStep = stopSlidingStep;

            if(constants.probe.firstShiftStep > static_cast<int32_t>(currentStep))
                return;

            scalar_64 const probeDistance
                = constants.geometry.shiftPerStep * static_cast<scalar_64>(currentStep);
            uint32_t const probeDistanceCells
                = uint32_t(math::floor(probeDistance / constants.geometry.cellExtent));
            uint32_t const probePositionCells
                = probeDistanceCells + constants.probe.startCell;

            scalar_64 const nextProbeDistance
                = constants.geometry.shiftPerStep * static_cast<scalar_64>(currentStep + 1);
            uint32_t const nextProbeDistanceCells
                = uint32_t(math::floor(nextProbeDistance / constants.geometry.cellExtent));
            uint32_t const nextProbePositionCells
                = nextProbeDistanceCells + constants.probe.startCell;

            bool const beyondInitialDomain = constants.probe.initialDomainExitStep <= currentStep;

            uint32_t const marginCell
                = probePositionCells % constants.geometry.cellsPerRank;
            uint32_t const nextCellIndex
                = nextProbePositionCells % constants.geometry.cellsPerRank;
            bool const probeCrossesLocalEdge = (nextCellIndex < marginCell);

            if(beyondInitialDomain && probeCrossesLocalEdge && unclampedStep <= stopSlidingStep)
            {
                incrementSlidesDone(currentStep);
                if(slideThisStep)
                    *slideThisStep = true;
            }

            if(firstLocalOffset)
            {
                *firstLocalOffset = nextCellIndex;
            }
        }

        void incrementSlidesDone(uint32_t const currentStep)
        {
            if(isSlideActive(currentStep) && lastSlideAt < currentStep)
            {
                slidesDone++;
                lastSlideAt = currentStep;
            }
        }

        bool firstCallStopSlide = true;

        bool slideEnabled = false;

        scalar_64 slideTriggerPoint;

        uint32_t slidesDone = 0u;

        uint32_t lastSlideAt = 0u;

        uint32_t stopSlidingStep = 0u;

        std::optional<WindowSlideSetup> cachedSlideSetup;

    public:
        static constexpr uint32_t slideAxis = 1;

        void setSlideTriggerPoint(scalar_64 const point)
        {
            slideTriggerPoint = point;
            cachedSlideSetup.reset();
        }

        void clearStateForTests()
        {
            slideEnabled = false;
            slideTriggerPoint = 0.0;
            slidesDone = 0u;
            lastSlideAt = 0u;
            stopSlidingStep = 0u;
            cachedSlideSetup.reset();
            firstCallStopSlide = true;
        }

        void setStopSlideStep(int32_t step)
        {
            auto const requestedStopStep = static_cast<uint32_t>(step);
            if(requestedStopStep < lastSlideAt)
                throw std::runtime_error("It is not allowed to stop the moving window in the past.");

            stopSlidingStep = requestedStopStep;

            if(firstCallStopSlide && stopSlidingStep != 0u)
            {
                slideEnabled = true;
                firstCallStopSlide = false;
            }
        }

        void setSlidesDone(uint32_t slides, uint32_t currentStep)
        {
            slidesDone = slides;
            lastSlideAt = currentStep;
        }

        uint32_t readSlidesDone(uint32_t currentStep)
        {
            querySlideState(currentStep, nullptr, nullptr);
            return slidesDone;
        }

        bool isEnabled() const
        {
            return slideEnabled;
        }

        bool isSlideActive(uint32_t const currentStep) const
        {
            return isEnabled() && currentStep < stopSlidingStep;
        }

        bool shouldSlideNow(uint32_t currentStep)
        {
            auto slideThisStep = false;

            if(slideEnabled)
            {
                querySlideState(currentStep, &slideThisStep, nullptr);
            }

            return slideThisStep;
        }

        bool hasNoBottomNeighbor(void) const
        {
            Mask exchange_link_mask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
            return !exchange_link_mask.isBitSet(Y_GROUP_START);
        }

        acclib::math::Vector<scalar_64, spatialDims> slideOriginOffsetCells(uint32_t currentStep)
        {
            auto offsets = acclib::math::Vector<scalar_64, spatialDims>::create(0);

            if(!slideEnabled)
                return offsets;

            auto const& constants = fetchCachedSetup();

            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();

            uint32_t const globalSlideExtent
                = gridPartition.getGlobalRegion().size[slideAxis] - constants.geometry.cellsPerRank;

            if(currentStep > stopSlidingStep)
                currentStep = stopSlidingStep;

            auto cellsAdvancedPerStep = constants.geometry.shiftPerStep / constants.geometry.cellExtent;

            auto firstStep = constants.probe.firstShiftStep > 0 ? constants.probe.firstShiftStep : 0;

            if(static_cast<int32_t>(currentStep) >= firstStep)
            {
                offsets[slideAxis] = constants.probe.startCell
                                         + cellsAdvancedPerStep * static_cast<scalar_64>(currentStep + 1)
                                         - globalSlideExtent;
            }

            return offsets;
        }

        static WindowSlider& sharedInstance()
        {
            static WindowSlider instance;
            return instance;
        }

        DomainSlice computeWindow(uint32_t currentStep)
        {
            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();

            DomainSlice window = makeDomainWindow(currentStep);
            auto const& constants = fetchCachedSetup();

            if(slideEnabled)
            {
                window.globalDimensions.size[slideAxis] -= constants.geometry.cellsPerRank;

                scalar_64 firstLocalOffset = 0.0;
                querySlideState(currentStep, nullptr, &firstLocalOffset);

                window.globalDimensions.offset[slideAxis] = firstLocalOffset;

                Mask const exchange_link_mask = Environment<spatialDims>::get().DomainDecomposer().getNeighborMask();
                bool const atTopEdge = !exchange_link_mask.isBitSet(TOP);
                bool const atBottomEdge = !exchange_link_mask.isBitSet(Y_GROUP_START);

                if (!(atTopEdge)) {
                    window.localDimensions.offset[slideAxis]
                        = gridPartition.getLocalRegion().offset[slideAxis] - firstLocalOffset;
                    if(atBottomEdge)
                    {
                        window.localDimensions.size[slideAxis] = firstLocalOffset;
                    }
                } else {
                    window.localDimensions.size[slideAxis] -= firstLocalOffset;
                }
            }

            return window;
        }

        DomainSlice makeDomainWindow(uint32_t currentStep) const
        {
            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            DomainSlice window;

            window.localDimensions = gridPartition.getLocalRegion();
            window.globalDimensions = Selection<spatialDims>(gridPartition.getGlobalRegion().size);

            return window;
        }
    };

}
