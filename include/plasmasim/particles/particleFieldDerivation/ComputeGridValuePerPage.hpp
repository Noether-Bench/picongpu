
#pragma once

#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/defines.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/ComputedAttributes.hpp"

#include <acclib/math/Vector.hpp>
#include <acclib/types.hpp>

#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            template<class T_FormFactor, class T_DerivedQuantity>
            HOST_DEVICE_INLINE vec1_64 ComputeGridValuePerPage<T_FormFactor, T_DerivedQuantity>::getSiUnit() const
            {
                return T_DerivedQuantity().getSiUnit();
            }

            template<class T_FormFactor, class T_DerivedQuantity>
            HOST_INLINE std::vector<scalar_64> ComputeGridValuePerPage<T_FormFactor, T_DerivedQuantity>::
                getSiDimension() const
            {
                return T_DerivedQuantity().getSiDimension();
            }

            template<class T_FormFactor, class T_DerivedQuantity>
            HOST_INLINE std::string ComputeGridValuePerPage<T_FormFactor, T_DerivedQuantity>::getName()
            {
                return T_DerivedQuantity::getName();
            }

            template<class T_FormFactor, class T_DerivedQuantity>
            HOST_DEVICE_INLINE void ComputeGridValuePerPage<T_FormFactor, T_DerivedQuantity>::fillAxisWeights(
                vecD_X const& pos,
                AxisWeightTable& axisWeight)
            {
                for(uint32_t d = 0; d < spatialDims; ++d)
                    for(int k = 0; k < cellsPerAxis; ++k)
                        axisWeight[d][k] = WeightFunctor()(scalar_X(k - lowerHalo) - pos[d]);
            }

            template<class T_FormFactor, class T_DerivedQuantity>
            template<
                typename T_ParticleRef,
                typename TVecTileCell,
                typename ScratchBox,
                typename T_Executor,
                typename T_AccPredicate>
            DEVICE_INLINE void ComputeGridValuePerPage<T_FormFactor, T_DerivedQuantity>::operator()(
                T_Executor const& worker,
                T_ParticleRef& particle,
                TVecTileCell const tileCell,
                T_AccPredicate& accSelector,
                ScratchBox& scratchBox)
            {
                T_DerivedQuantity quantityEvaluator;

                if(accSelector(worker, particle))
                {
                    vecD_X const pos = particle[position_];
                    auto const particleValue = quantityEvaluator(particle);

                    int const cellInTileIdx = particle[cellInTile_];
                    NdVector<TVecTileCell::dim> const containingCell
                        = acclib::math::linearToNdCoords(TileCellSize::toRuntimeVector(), cellInTileIdx);
                    auto scratchViewAtParticle = scratchBox.shift(containingCell);

                    AxisWeightTable axisWeight;
                    fillAxisWeights(pos, axisWeight);

                    NdVector<spatialDims> const lowerReach(LowerHalo().toRuntimeVector());
                    NdVector<spatialDims> const reachExtent = NdVector<spatialDims>::create(cellsPerAxis);

                    int const numTouchedCells = reachExtent.componentProduct();

                    for(int i = 0; i < numTouchedCells; ++i)
                    {
                        NdVector<spatialDims> const marginCell = acclib::math::linearToNdCoords(reachExtent, i);

                        NdVector<spatialDims> const relativeCellOffset = marginCell - lowerReach;

                        scalar_X assign(1.0);
                        for(uint32_t d = 0; d < spatialDims; ++d)
                            assign *= axisWeight[d][marginCell[d]];

                        alpaka::atomicAdd(
                            worker.getAccelerator(),
                            &(scratchViewAtParticle(relativeCellOffset).x()),
                            assign * particleValue,
                            ::alpaka::hierarchy::Threads{});
                    }
                }
            }

        }
    }
}
