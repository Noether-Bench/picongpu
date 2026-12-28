
#pragma once

#include <acclib/meta/conversion/ListOfTypes.hpp>

#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ChainedDerive_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/ComputeGridValuePerPage_iface.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace projectedAttributes
            {
                struct WeightedPerpVelocitySq
                {
                    HOST_DEVICE_INLINE vec1_64 getSiUnit() const;

                    HOST_INLINE std::vector<scalar_64> getSiDimension() const
                    {
                        std::vector<scalar_64> unitDimension(7, 0.0);
                        unitDimension.at(BaseUnitIndex::length) = 1.0;
                        unitDimension.at(BaseUnitIndex::mass) = 1.0;
                        unitDimension.at(BaseUnitIndex::time) = -1.0;
                        return unitDimension;
                    }

                    HOST_INLINE static std::string getName()
                    {
                        return "vPerp2";
                    }

                    template<typename T_ParticleRef>
                    DEVICE_INLINE scalar_X operator()(T_ParticleRef& particle) const;
                };

                HOST_DEVICE_INLINE vec1_64 WeightedPerpVelocitySq::getSiUnit() const
                {
                    return sim.unit.speed() * sim.unit.speed();
                }

                template<typename T_ParticleRef>
                DEVICE_INLINE scalar_X WeightedPerpVelocitySq::operator()(T_ParticleRef& particle) const
                {
                    scalar_X const weighting = particle[weighting_];
                    scalar_X const mass = plasmasim::traits::attribute::particleMassOf(weighting, particle);
                    vec3_X const velocityFunctor = plasmasim::MomentumVelocity{}(particle[momentum_], mass);
                    return weighting * (velocityFunctor[1] * velocityFunctor[1] + velocityFunctor[2] * velocityFunctor[2]);
                }

                template<>
                struct UsesWeighting<WeightedPerpVelocitySq> : std::true_type
                {
                };

            }
        }
    }


    namespace gridDerivation = particles::particleFieldDerivation;

    using PerpDerivation = gridDerivation::mergedAttributes::MeanQuantity<
        gridDerivation::projectedAttributes::WeightedPerpVelocitySq>;
    using PerpSqFieldOps = MakeList_t<
        gridDerivation::CreateFieldScratchOperation_t<ElectronsSparse, PerpDerivation>,
        gridDerivation::CreateFieldScratchOperation_t<ElectronsDense, PerpDerivation>>;
    using MeanVelocityX
        = gridDerivation::CreateSuitable_t<AllSpeciesList, gridDerivation::mergedAttributes::MeanVelocity<0>>;
    using MeanEnergyIons = gridDerivation::CreateSuitable_t<
        MakeList_t<IonsDense, IonsSparse>,
        gridDerivation::mergedAttributes::MeanQuantity<gridDerivation::projectedAttributes::ParticleEnergy>>;
    using FieldScratchSolvers = MakeList_t<PerpSqFieldOps, MeanVelocityX, MeanEnergyIons>;


    using NativeSavedFields = MakeList_t<>;

    using SavedFieldList = MakeList_t<FieldScratchSolvers>;


    using SavedParticleList = MakeList_t<>;

}
