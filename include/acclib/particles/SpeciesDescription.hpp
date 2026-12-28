
#pragma once

#include "acclib/GuardPolicySet.hpp"
#include "acclib/meta/conversion/WrapInList.hpp"
#include "acclib/meta/conversion/Unique.hpp"
#include "acclib/particles/HandlingPolicies.hpp"

namespace acclib
{
    template<
        typename T_SpeciesName,
        typename T_SlotCount,
        typename T_TileSize,
        typename T_AttributeTypeList,
        typename T_FlagSet = mp_list<>,
        typename T_GuardRegionPolicy
        = GuardPolicySet<particles::policies::ShareParticles, particles::policies::PurgeParticles>,
        typename T_MixinList = mp_list<>,
        typename T_PageExtensionList = mp_list<>>
    struct SpeciesDescription
    {
        using Name = T_SpeciesName;
        using SlotCount = T_SlotCount;
        using TileCellSize = T_TileSize;
        using AttributeTypeList = WrapInList<T_AttributeTypeList>;
        using FlagTypeList = WrapInList<T_FlagSet>;
        using GuardPolicySet = T_GuardRegionPolicy;
        using MixinList = WrapInList<T_MixinList>;
        using PageExtensionList = WrapInList<T_PageExtensionList>;

        ACCLIB_CASSERT_MSG(
            _error_species_attribute_list_has_duplicates____check_your_speciesDefinition_param_file,
            isUnique<AttributeTypeList>);
        ACCLIB_CASSERT_MSG(
            _error_species_flag_list_has_duplicates____check_your_speciesDefinition_param_file,
            isUnique<FlagTypeList>);
    };

    template<typename T_SourceDescription, typename T_NewAttributeTypeList>
    struct ReplaceAttributeTypeList
    {
        using SourceDescription = T_SourceDescription;
        using type = SpeciesDescription<
            typename SourceDescription::Name,
            typename SourceDescription::SlotCount,
            typename SourceDescription::TileCellSize,
            WrapInList<T_NewAttributeTypeList>,
            typename SourceDescription::FlagTypeList,
            typename SourceDescription::GuardPolicySet,
            typename SourceDescription::MixinList,
            typename SourceDescription::PageExtensionList>;
    };

    template<typename T_SourceDescription, typename T_NewPageExtensionList>
    struct ReplacePageExtensionList
    {
        using SourceDescription = T_SourceDescription;
        using type = SpeciesDescription<
            typename SourceDescription::Name,
            typename SourceDescription::SlotCount,
            typename SourceDescription::TileCellSize,
            typename SourceDescription::AttributeTypeList,
            typename SourceDescription::FlagTypeList,
            typename SourceDescription::GuardPolicySet,
            typename SourceDescription::MixinList,
            WrapInList<T_NewPageExtensionList>>;
    };

}
