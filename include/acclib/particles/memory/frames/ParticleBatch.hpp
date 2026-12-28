
#pragma once

#include "acclib/math/KeyedTuple.hpp"
#include "acclib/meta/LookupKeyByAlias.hpp"
#include "acclib/meta/conversion/TransformList.hpp"
#include "acclib/meta/conversion/ListToTable.hpp"
#include "acclib/particles/SpeciesDescription.hpp"
#include "acclib/particles/boostAdapters/SequenceMixin.hpp"
#include "acclib/particles/page_types.hpp"
#include "acclib/particles/memory/dataRecords/KinematicSnapshot.hpp"
#include "acclib/traits/FlagTypeLookup.hpp"
#include "acclib/traits/FlagPresence.hpp"
#include "acclib/traits/TagPresence.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/apply.hpp>

namespace acclib
{
    namespace mathNs = acclib::math;

    template<typename T_PairFactory, typename T_ParticleLayout>
    struct ParticleBatch;

    template<typename T_PairFactory, typename T_ParticleLayout>
    struct ParticleBatch
        : protected mathNs::KeyedTuple<
              typename ListToTable<typename T_ParticleLayout::AttributeTypeList, T_PairFactory>::type>
        , public SequenceMixin<mp_append<
              typename T_ParticleLayout::MixinList,
              typename TransformList<
                  typename T_ParticleLayout::PageExtensionList,
                  boost::mpl::apply1<boost::mpl::_1, ParticleBatch<T_PairFactory, T_ParticleLayout>>>::type>>
    {
        using SpeciesDescription = T_ParticleLayout;
        using Name = typename SpeciesDescription::Name;
        using SlotCount = typename SpeciesDescription::SlotCount;
        static constexpr uint32_t pageCapacity = SlotCount::value;
        using AttributeTypeList = typename SpeciesDescription::AttributeTypeList;
        using MixinList = typename SpeciesDescription::MixinList;
        using FlagSet = typename SpeciesDescription::FlagTypeList;
        using PageExtensionList = typename SpeciesDescription::PageExtensionList;
        using BaseType = mathNs::KeyedTuple<typename ListToTable<AttributeTypeList, T_PairFactory>::type>;

        using ParticleRef = acclib::KinematicSnapshot<ParticleBatch>;

        using TileCellSize = typename SpeciesDescription::TileCellSize;
        static_assert(
            acclib::math::CT::extentProd<TileCellSize>::type::value <= pageCapacity,
            "Cells per tilecell must be <= the number of particle slots in a frame!");

    public:
        HOST_DEVICE_INLINE ParticleRef operator[](uint32_t const idx)
        {
            return ParticleRef(*this, idx);
        }

        HOST_DEVICE_INLINE const ParticleRef operator[](uint32_t const idx) const
        {
            return ParticleRef(*this, idx);
        }

        template<typename T_Key>
        HOST_DEVICE_INLINE auto& getTagData(T_Key const)
        {
            using Key = typename LookupKeyByAlias<AttributeTypeList, T_Key, faultPolicies::ThrowMissingValue>::type;
            return BaseType::operator[](Key());
        }

        template<typename T_Key>
        HOST_DEVICE_INLINE const auto& getTagData(T_Key const) const
        {
            using Key = typename LookupKeyByAlias<AttributeTypeList, T_Key, faultPolicies::ThrowMissingValue>::type;
            return BaseType::operator[](Key());
        }

        HOST_INLINE static std::string getName()
        {
            return Name::str();
        }
    };

    namespace traits
    {
        template<typename T_TagName, typename T_PairFactory, typename T_ParticleLayout>
        struct TagPresence<acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>, T_TagName>
        {
        private:
            using PageType = acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>;

        public:
            using AttributeTypeList = typename PageType::AttributeTypeList;
            using ResolvedAliasKey = typename LookupKeyByAlias<AttributeTypeList, T_TagName>::type;

            using type = boost::mp11::mp_contains<AttributeTypeList, ResolvedAliasKey>;
        };

        template<typename T_TagName, typename T_PairFactory, typename T_ParticleLayout>
        struct FlagPresence<acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>, T_TagName>
        {
        private:
            using PageType = acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>;
            using ResolvedAliasKey = typename acclib::traits::FlagTypeLookup<PageType, T_TagName>::type;
            using FlagSet = typename PageType::FlagSet;

        public:
            using type = mp_contains<FlagSet, ResolvedAliasKey>;
        };

        template<typename T_TagName, typename T_PairFactory, typename T_ParticleLayout>
        struct FlagTypeLookup<acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>, T_TagName>
        {
        private:
            using PageType = acclib::ParticleBatch<T_PairFactory, T_ParticleLayout>;
            using FlagSet = typename PageType::FlagSet;

        public:
            using type = typename LookupKeyByAlias<FlagSet, T_TagName>::type;
        };

    }

}
