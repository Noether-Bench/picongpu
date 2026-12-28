
#pragma once

#include "plasmasim/fields/depositionScheme/EmZ/LineCurrentDeposit.hpp"
#include "plasmasim/fields/depositionScheme/EmZ/EmZ_iface.hpp"
#include "plasmasim/fields/depositionScheme/ChargeConserving/Line.hpp"
#include "plasmasim/fields/depositionScheme/segmentSplitPoint.hpp"

namespace plasmasim
{
    namespace currentDeposit
    {
        template<typename T_FormFactor, typename T_DepositPolicy>
        struct EmZ
        {
            using ChargeSpreadShape = typename T_FormFactor::ChargeDepositOnSupport;
            static constexpr int supp = ChargeSpreadShape::support;

            static constexpr int currentLowerSpan = supp / 2 + 1 - (supp + 1) % 2;
            static constexpr int currentUpperSpan = (supp + 1) / 2 + 1;
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, currentLowerSpan>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, currentUpperSpan>::type;

            ACCLIB_CASSERT_MSG(
                __EmZ_supercell_or_number_of_guard_supercells_is_too_small_for_stencil,
                sizeof(T_FormFactor*)
                    && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                           >= currentLowerSpan
                    && acclib::math::CT::min<typename acclib::math::CT::mul<TileCellSize, GuardCellCount>::type>::type::value
                           >= currentUpperSpan);

            static constexpr int begin = ChargeSpreadShape::begin;
            static constexpr int end = begin + supp;
            static_assert(ChargeSpreadShape::end + 1 == end);

            template<typename CurrentBoxParam, typename T_Executor>
            DEVICE_INLINE void operator()(
                T_Executor const& worker,
                CurrentBoxParam currentDataBox,
                vecD_X const trackEnd,
                vec3_X const velocityFunctor,
                scalar_X const charge,
                scalar_X const
            )
            {
                vecD_X trackStart;
                vecD_X crossingPos;
                NdVector<spatialDims> startCellShift, endCellShift;

                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    scalar_X const displacementCells
                        = (velocityFunctor[d] * sim.scaledUnits.getStepSize()) / sim.scaledUnits.getCellExtent()[d];
                    trackStart[d] = trackEnd[d] - displacementCells;

                    constexpr bool hasEvenSupport = (supp % 2 == 0);
                    crossingPos[d]
                        = segmentSplitPoint<hasEvenSupport>(trackStart[d], trackEnd[d], startCellShift[d], endCellShift[d]);
                }

                scalar_X const chargePerCellVolume = charge / sim.scaledUnits.getCellExtent().componentProduct();

                emz::LineCurrentDeposit<T_DepositPolicy, ChargeSpreadShape, begin, end> lineDeposit;

                lineDeposit(
                    worker,
                    currentDataBox.shift(startCellShift),
                    segmentInCell(trackStart, crossingPos, startCellShift),
                    chargePerCellVolume);

                bool const crossesCellBoundary = (startCellShift != endCellShift);
                if(crossesCellBoundary)
                    lineDeposit(
                        worker,
                        currentDataBox.shift(endCellShift),
                        segmentInCell(crossingPos, trackEnd, endCellShift),
                        chargePerCellVolume);

                if constexpr(spatialDims == 2)
                {
                    NdVector<spatialDims> lowerCellShift;
                    for(uint32_t d = 0; d < spatialDims; ++d)
                        lowerCellShift[d] = math::min(startCellShift[d], endCellShift[d]);

                    emz::LineCurrentDeposit<T_DepositPolicy, typename T_FormFactor::ChargeDepositShape, begin, end + 1, AXES2>
                        zCurrentDeposit;
                    zCurrentDeposit.depositZComponent(
                        worker,
                        segmentInCell(trackStart, trackEnd, lowerCellShift),
                        velocityFunctor.z() * chargePerCellVolume,
                        currentDataBox.shift(lowerCellShift));
                }
            }

            //! the part of the track from one point to another, relative to the cell it is deposited from
            DEVICE_INLINE static Line<vecD_X> segmentInCell(
                vecD_X const& from,
                vecD_X const& to,
                NdVector<spatialDims> const& cellShift)
            {
                Line<vecD_X> line;
                for(uint32_t d = 0; d < spatialDims; ++d)
                {
                    line.m_startPt[d] = from[d] - cellShift[d];
                    line.m_endPt[d] = to[d] - cellShift[d];
                }
                return line;
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "EmZ (ChargeConserving-Zigzag, EZ)");
                return propertyList;
            }
        };

    }

}
