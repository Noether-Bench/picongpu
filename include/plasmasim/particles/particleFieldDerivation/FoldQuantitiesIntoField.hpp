
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/FieldScratch.hpp"
#include "plasmasim/particles/particleFieldDerivation/ProjectToGrid.hpp"
#include "plasmasim/particles/particleFieldDerivation/mergedAttributes/CombinedQuantities_iface.hpp"
#include "plasmasim/plugins/misc/SpeciesWithFilter.hpp"

#include <acclib/Environment.hpp>
#include <acclib/dataHandling/DatasetRegistry.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/type/Region.hpp>

#include <cstdint>

namespace plasmasim
{
    namespace particles
    {
        namespace particleFieldDerivation
        {
            namespace detail
            {
                template<typename T_ParticleGroup>
                struct MakeSpeciesFilter
                {
                    using type = typename plugins::misc::SpeciesWithFilter<T_ParticleGroup>;
                };

                template<typename... T>
                struct MakeSpeciesFilter<plugins::misc::SpeciesWithFilter<T...>>
                {
                    using type = typename plugins::misc::SpeciesWithFilter<T...>;
                };

                template<typename T_Combiner, typename T_SpeciesSelection, typename T_DerivedQuantity>
                struct CombineWithNextField
                {
                    HOST_INLINE void operator()(
                        FieldScratch& fieldScratch1,
                        FieldScratch& fieldScratch2,
                        uint32_t const& currentStep,
                        TilingDesc const cellSetup,
                        uint32_t const& extraSlotIndex) const
                    {
                        using QuantityFieldOperation = particles::particleFieldDerivation::
                            GetFieldScratchOperationForFilteredSpecies_t<T_SpeciesSelection, T_DerivedQuantity>;

                        using FieldUpdater = typename QuantityFieldOperation::FieldUpdater;
                        using Species = typename QuantityFieldOperation::Species;
                        using Filter = typename QuantityFieldOperation::Filter;
                        auto event
                            = particles::particleFieldDerivation::ProjectToGrid<INNER + OUTER, FieldUpdater, Species, Filter>()(
                                fieldScratch2,
                                currentStep,
                                extraSlotIndex);
                        if(event.has_value())
                            eventHub::assignTransactionEvent(*event);
                        modifyFieldScratchByField<INNER + OUTER, T_Combiner>(fieldScratch1, cellSetup, fieldScratch2);
                    }
                };
            }

            template<uint32_t REGION, typename T_SpeciesTypes, typename T_Combiner, typename T_DerivedQuantity>
            struct FoldQuantitiesIntoField
            {
                void operator()(
                    FieldScratch& fieldScratch1,
                    uint32_t const& currentStep,
                    TilingDesc const cellSetup,
                    uint32_t const& spareSlot) const
                {
                    using FilteredSpeciesList
                        = acclib::mp_transform_q<acclib::mp_quote_trait<detail::MakeSpeciesFilter>, T_SpeciesTypes>;

                    using HeadFilteredSpecies = acclib::mp_at_c<FilteredSpeciesList, 0>;
                    using TailFilteredSpecies = acclib::mp_pop_front<FilteredSpeciesList>;


                    using QuantityFieldOperation = particles::particleFieldDerivation::
                        GetFieldScratchOperationForFilteredSpecies_t<HeadFilteredSpecies, T_DerivedQuantity>;

                    using FieldUpdater = typename QuantityFieldOperation::FieldUpdater;
                    using Filter = typename QuantityFieldOperation::Filter;
                    using Species = typename QuantityFieldOperation::Species;
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto event = particles::particleFieldDerivation::ProjectToGrid<REGION, FieldUpdater, Species, Filter>()(
                        fieldScratch1,
                        currentStep,
                        spareSlot);
                    if(event.has_value())
                        eventHub::assignTransactionEvent(*event);

                    if constexpr(!acclib::mp_empty<TailFilteredSpecies>::value)
                    {
                        auto fieldScratch2 = dc.get<FieldScratch>(FieldScratch::getSimDataId(spareSlot));
                        acclib::meta::IndexSweep<
                            TailFilteredSpecies,
                            detail::CombineWithNextField<T_Combiner, boost::mpl::_1, T_DerivedQuantity>>{}(
                            fieldScratch1,
                            *fieldScratch2,
                            currentStep,
                            cellSetup,
                            spareSlot + 1u);
                    }
                }
            };
        }
    }
}
