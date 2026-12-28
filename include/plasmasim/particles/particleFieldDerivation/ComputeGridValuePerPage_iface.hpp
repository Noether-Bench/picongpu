

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/Fields_iface.hpp"
#include "plasmasim/particles/filter/filter_iface.hpp"
#include "plasmasim/particles/particleFieldDerivation/FilteredDerivedQuantity.hpp"
#include "plasmasim/particles/particleFieldDerivation/projectedAttributes/DerivedQuantities_iface.hpp"
#include "plasmasim/particles/shapes.hpp"
#include "plasmasim/particles/traits/GenerateSolversIfSpeciesSuitable.hpp"
#include "plasmasim/particles/traits/GetShape.hpp"
#include "plasmasim/plugins/misc/SpeciesWithFilter.hpp"

#include <acclib/meta/conversion/WrapInList.hpp>

#include <boost/mpl/placeholders.hpp>

#include <vector>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            template<class T_FormFactor, class T_DerivedQuantity>
            class ComputeGridValuePerPage
            {
            public:
                using WeightFunctor = typename T_FormFactor::ChargeDepositShape;
                static constexpr int supp = WeightFunctor::support;
                static constexpr int cellsPerAxis = supp + 1;

                static constexpr int lowerHalo = supp / 2;
                static constexpr int upperHalo = cellsPerAxis - 1 - lowerHalo;
                using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, lowerHalo>::type;
                using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, upperHalo>::type;

                HOST_DEVICE_INLINE ComputeGridValuePerPage() = default;

                HOST_DEVICE_INLINE vec1_64 getSiUnit() const;

                HOST_INLINE std::vector<scalar_64> getSiDimension() const;

                HOST_INLINE static std::string getName();

                template<
                    typename T_ParticleRef,
                    typename TVecTileCell,
                    typename ScratchBox,
                    typename T_Executor,
                    typename T_AccPredicate>
                DEVICE_INLINE void operator()(
                    T_Executor const& worker,
                    T_ParticleRef& particle,
                    TVecTileCell const tileCell,
                    T_AccPredicate& accSelector,
                    ScratchBox& scratchBox);

            private:
                using AxisWeightTable = scalar_X[spatialDims][cellsPerAxis];

                HOST_DEVICE_INLINE static void fillAxisWeights(vecD_X const& pos, AxisWeightTable& axisWeight);
            };

            namespace detail
            {
                template<typename T_ParticleGroup, typename T_DerivedQuantity>
                struct GetQuantityFormFactor
                {
                    using type = typename plasmasim::traits::GetShape<T_ParticleGroup>::type;
                };

                template<typename T_ParticleGroup>
                struct GetQuantityFormFactor<T_ParticleGroup, projectedAttributes::Counter>
                {
                    using type = shapes::Counter;
                };

                template<typename T_ParticleGroup>
                struct GetQuantityFormFactor<T_ParticleGroup, projectedAttributes::MacroParticleCount>
                {
                    using type = shapes::Counter;
                };

                template<typename T_ParticleGroup, typename T_DerivedQuantity>
                using GetQuantityFormFactor_t = typename GetQuantityFormFactor<T_ParticleGroup, T_DerivedQuantity>::type;

            }

            template<typename T_ParticleGroup, typename T_DerivedQuantity, typename T_Predicate = filter::All>
            struct CreateFieldScratchOperation
            {
                using formFactorType = detail::GetQuantityFormFactor_t<T_ParticleGroup, T_DerivedQuantity>;

                using OperationPerPage = ComputeGridValuePerPage<formFactorType, T_DerivedQuantity>;
                using type = FieldScratchOperation<OperationPerPage, T_ParticleGroup, T_Predicate>;
            };

            template<typename T_ParticleGroup, typename T_DerivedQuantity, typename T_Predicate = filter::All>
            using CreateFieldScratchOperation_t =
                typename CreateFieldScratchOperation<T_ParticleGroup, T_DerivedQuantity, T_Predicate>::type;


            template<typename T_SpeciesSelection, typename T_DerivedQuantity>
            struct GetFieldScratchOperationForFilteredSpecies;

            template<typename T_DerivedQuantity, typename... T>
            struct GetFieldScratchOperationForFilteredSpecies<plugins::misc::SpeciesWithFilter<T...>, T_DerivedQuantity>
            {
                using type = CreateFieldScratchOperation_t<
                    typename plugins::misc::SpeciesWithFilter<T...>::Species,
                    T_DerivedQuantity,
                    typename plugins::misc::SpeciesWithFilter<T...>::Filter>;
            };

            template<typename T_SpeciesSelection, typename T_DerivedQuantity>
            using GetFieldScratchOperationForFilteredSpecies_t =
                typename GetFieldScratchOperationForFilteredSpecies<T_SpeciesSelection, T_DerivedQuantity>::type;

            template<typename T_SpeciesList, typename T_DerivedQuantity, typename T_Predicate = filter::All>
            struct CreateSuitable
            {
                using CandidateSpecies = acclib::WrapInList<T_SpeciesList>;
                using FilteredQuantity = FilteredDerivedQuantity<T_DerivedQuantity, T_Predicate>;

                using type = typename traits::GenerateSolversIfSpeciesSuitable<
                    CreateFieldScratchOperation<boost::mpl::_1, T_DerivedQuantity, T_Predicate>,
                    CandidateSpecies,
                    FilteredQuantity>::type;
            };

            template<typename T_SpeciesList, typename T_DerivedQuantity, typename T_Predicate = filter::All>
            using CreateSuitable_t = typename CreateSuitable<T_SpeciesList, T_DerivedQuantity, T_Predicate>::type;

        }
    }
}
