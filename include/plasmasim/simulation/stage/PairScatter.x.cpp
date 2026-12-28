

#include "plasmasim/simulation/stage/PairScatter.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/binaryScatter/binaryScatter.hpp"
#include "plasmasim/particles/binaryScatter/collisionFieldIds.hpp"
#include "plasmasim/particles/filter/filter.hpp"
#include "plasmasim/particles/param.hpp"
#include "plasmasim/particles/particleFieldDerivation/ProjectToGrid.hpp"
#include "plasmasim/particles/particleFieldDerivation/FoldQuantitiesIntoField.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/CombinedQuantities_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/AttributeBundle.hpp"
#include "plasmasim/dimless/checkpoints_scaled.hpp"

#include <acclib/Environment.hpp>
#include <acclib/algorithms/CollectiveReduction.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/memory/boxes/DataAccessorUnaryMap.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/mpi/MPISubgroupReducer.hpp>
#include <acclib/mpi/reductionStrategies/Reduce.hpp>

#include <cstdint>
#include <iostream>
#include <utility>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            namespace binaryScatter
            {
                struct DispatchScatterers
                {
                    template<std::size_t... I>
                    HOST_INLINE void operator()(
                        std::index_sequence<I...>,
                        std::shared_ptr<DeviceMemoryPool> const& memPool,
                        uint32_t const& currentStep)
                    {
                        (particles::binaryScatter::InvokeCollider<
                             acclib::mp_at_c<particles::binaryScatter::ColliderList, I>,
                             I>{}(memPool, currentStep),
                         ...);
                    }
                };

                template<typename T_Item>
                struct ElementwiseRoot
                {
                    using result = T_Item;

                    HOST_DEVICE_INLINE result operator()(T_Item vector) const
                    {
                        using ScalarType = typename T_Item::type;
                        return T_Item(math::sqrt(static_cast<ScalarType>(vector)));
                    }
                };

                struct ComputeShieldRadiusSq
                {
                    static constexpr scalar_X sphereVolumeFactor = 2.0_X * acclib::math::Pi<scalar_X>::doubleValue / 3.0_X;

                    template<typename T_Backend>
                    DEVICE_INLINE void operator()(T_Backend const& acc, vec1_X& invRadiusSq, vec1_X const& accumulatedDensity) const
                    {
                        if(invRadiusSq[0] <= std::numeric_limits<scalar_X>::min())
                        {
                            invRadiusSq[0] = 0.0_X;
                            return;
                        }
                        scalar_X const radiusSq = 1.0_X / invRadiusSq[0];
                        invRadiusSq[0] = math::max(radiusSq, interparticleSpacingSq(accumulatedDensity));
                    }

                    DEVICE_INLINE static scalar_X interparticleSpacingSq(vec1_X const& accumulatedDensity)
                    {
                        scalar_X const peakDensity
                            = accumulatedDensity[0] * static_cast<scalar_X>(sim.unit.nominalNumParticlesPerMacroParticle());
                        scalar_X const val = sphereVolumeFactor * peakDensity;
                        scalar_X const minSpacing = 1.0_X / math::cbrt(val);
                        return minSpacing * minSpacing;
                    }
                };
            }

            void debug(uint32_t const currentStep, std::shared_ptr<FieldScratch> const& shieldRadiusSq)
            {
                if constexpr(particles::binaryScatter::printScreeningRadius)
                {
                    algorithms::CollectiveReduction maxReducer(1024);
                    maxReducer.participate(true);
                    using RootDataBox = DataAccessorUnaryMap<
                        typename GridStore<vec1_X, spatialDims>::FieldViewType,
                        binaryScatter::ElementwiseRoot>;
                    DataAccessorDim1<RootDataBox> dim1Reader(
                        RootDataBox(shieldRadiusSq->getDeviceView().shift(
                            shieldRadiusSq->getCellLayout().guardExtentND())),
                        shieldRadiusSq->getCellLayout().coreExtentND());
                    auto const elements = static_cast<uint32_t>(
                        shieldRadiusSq->getCellLayout().coreExtentND().componentProduct());
                    auto summedCount = maxReducer(acclib::math::operation::Add(), dim1Reader, elements);

                    mpi::MPISubgroupReducer reduce{};
                    auto localVoxelExtent = static_cast<uint64_t>(elements);
                    uint64_t reducedCellCount;
                    reduce(
                        acclib::math::operation::Add(),
                        &reducedCellCount,
                        &localVoxelExtent,
                        1,
                        mpi::reductionStrategies::Reduce());

                    if(reduce.isResultReady(mpi::reductionStrategies::Reduce()))
                    {
                        std::ofstream dumpFile{};
                        std::string fileName = "average_debye_length_for_collisions.dat";
                        dumpFile.open(fileName.c_str(), std::ofstream::out | std::ostream::app);
                        dumpFile << currentStep << " " << std::scientific
                                << static_cast<scalar_64>(summedCount[0]) / static_cast<scalar_64>(reducedCellCount)
                                       * sim.unit.length()
                                << std::endl;
                        dumpFile.flush();
                        dumpFile.close();
                    }
                }
            }

            void PairScatter::operator()(TilingDesc const cellSetup, uint32_t const currentStep) const
            {
                constexpr auto numScreeningPopulations
                    = acclib::mp_size<plasmasim::particles::binaryScatter::ScreeningSpeciesSeq>::value;
                if constexpr(numScreeningPopulations > 0u)
                {
                    constexpr size_t fieldTmpSlotsNeeded = numScreeningPopulations == 1u ? 2 : 3;

                    ACCLIB_CASSERT_MSG(
                        _please_allocate_enough_FieldTmp_in_memory_param,
                        fieldScratchNumSlots >= fieldTmpSlotsNeeded || numScreeningPopulations == 0u);
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    using SpeciesSet = plasmasim::particles::binaryScatter::ScreeningSpeciesSeq;
                    constexpr uint32_t slot = plasmasim::particles::binaryScatter::screeningSlotId;
                    auto shieldRadiusSq = dc.get<FieldScratch>(FieldScratch::getSimDataId(slot));
                    particles::particleFieldDerivation::FoldQuantitiesIntoField<
                        INNER + OUTER,
                        SpeciesSet,
                        acclib::math::operation::Add,
                        particles::particleFieldDerivation::mergedAttributes::InvScreeningLengthSquared>{}(
                        *shieldRadiusSq,
                        currentStep,
                        cellSetup,
                        slot + 1u);

                    auto peakDensityField = dc.get<FieldScratch>(FieldScratch::getSimDataId(slot + 1u));
                    particles::particleFieldDerivation::FoldQuantitiesIntoField<
                        INNER + OUTER,
                        SpeciesSet,
                        acclib::math::operation::Max,
                        particles::particleFieldDerivation::projectedAttributes::CountPerVolume>{}(
                        *peakDensityField,
                        currentStep,
                        cellSetup,
                        slot + 2u);

                    modifyFieldScratchByField<INNER + OUTER, binaryScatter::ComputeShieldRadiusSq>(
                        *shieldRadiusSq,
                        cellSetup,
                        *peakDensityField);
                    peakDensityField.reset();
                    debug(currentStep, shieldRadiusSq);
                }
                constexpr size_t scatterStageCount = acclib::mp_size<particles::binaryScatter::ColliderList>::value;
                std::make_index_sequence<scatterStageCount> scatterIndexSeq{};
                binaryScatter::DispatchScatterers{}(scatterIndexSeq, m_heap, currentStep);
            }


        }
    }
}
