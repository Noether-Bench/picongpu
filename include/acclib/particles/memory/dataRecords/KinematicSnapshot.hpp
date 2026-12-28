
#pragma once

#include "acclib/meta/IndexSweep.hpp"
#include "acclib/meta/LookupKeyByAlias.hpp"
#include "acclib/meta/conversion/DropFromList.hpp"
#include "acclib/meta/conversion/ExpandAliases.hpp"
#include "acclib/meta/LookupFailurePolicies.hpp"
#include "acclib/particles/boostAdapters/SequenceMixin.hpp"
#include "acclib/particles/operations/Assign.hpp"
#include "acclib/particles/operations/CopyValueTag.hpp"
#include "acclib/particles/operations/TransferAttribute.hpp"
#include "acclib/particles/operations/DropAttributes.hpp"
#include "acclib/particles/operations/ResetAttribute.hpp"
#include "acclib/static_assert.hpp"
#include "acclib/traits/FlagTypeLookup.hpp"
#include "acclib/traits/FlagPresence.hpp"
#include "acclib/traits/TagPresence.hpp"
#include "acclib/traits/AliasUnwrap.hpp"
#include "acclib/types.hpp"

#include <boost/mpl/accumulate.hpp>
#include <boost/mpl/placeholders.hpp>
#include <boost/mpl/plus.hpp>

#include <type_traits>

namespace acclib
{
    template<typename T_PageType, typename T_AttributeTypeList = typename T_PageType::AttributeTypeList>
    struct KinematicSnapshot : public SequenceMixin<typename T_PageType::MixinList>
    {
    private:
        template<typename T_ValueTag>
        struct ValueByteSize
        {
            using ResolvedValueTag = typename acclib::traits::AliasUnwrap<T_ValueTag>::type;
            using type = boost::mpl::integral_c<size_t, sizeof(typename ResolvedValueTag::type)>;
        };

    public:
        using PageType = T_PageType;
        using AttributeTypeList = T_AttributeTypeList;
        using Name = typename PageType::Name;

        using TileCellSize = typename PageType::TileCellSize;
        using MixinList = typename PageType::MixinList;

        static constexpr size_t byteFootprint()
        {
            namespace boostMetaLib = boost::mpl;
            return boostMetaLib::accumulate<
                AttributeTypeList,
                boostMetaLib::integral_c<size_t, 0u>,
                boostMetaLib::plus<boostMetaLib::_1, ValueByteSize<boostMetaLib::_2>>>::type::value;
        }

        ACCLIB_ALIGN(frame, PageType*) = nullptr;

        ACCLIB_ALIGN(idx, uint32_t) = std::numeric_limits<uint32_t>::max();

        HOST_DEVICE_INLINE void clearHandle()
        {
            frame = nullptr;
        }

        HOST_DEVICE_INLINE bool isHandleLive() const
        {
            return frame != nullptr;
        }

        HOST_DEVICE_INLINE KinematicSnapshot() = default;

        HOST_DEVICE_INLINE KinematicSnapshot(PageType& frame, uint32_t idx) : frame(&frame), idx(idx)
        {
        }

        template<typename T_ForeignParticle>
        HOST_DEVICE_INLINE KinematicSnapshot(T_ForeignParticle const& other) : frame(other.frame)
                                                        , idx(other.idx)
        {
        }

        template<typename T_Key>
        HOST_DEVICE_INLINE auto& operator[](T_Key const key)
        {
            ACCLIB_CASSERT_MSG_TYPE(tag_missing_error, T_Key, traits::TagPresence<KinematicSnapshot, T_Key>::type::value);

            return frame->getTagData(key)[idx];
        }

        template<typename T_Key>
        HOST_DEVICE_INLINE const auto& operator[](T_Key const key) const
        {
            ACCLIB_CASSERT_MSG_TYPE(tag_missing_error, T_Key, traits::TagPresence<KinematicSnapshot, T_Key>::type::value);

            return frame->getTagData(key)[idx];
        }

        HOST_DEVICE_INLINE
        KinematicSnapshot& operator=(KinematicSnapshot const& other) = default;

        template<typename T_Executor, typename T_ForeignPageType, typename T_ForeignValueSeq>
        HOST_DEVICE_INLINE void derive(
            T_Executor const& worker,
            IdCounter& idCounter,
            acclib::KinematicSnapshot<T_ForeignPageType, T_ForeignValueSeq> const& sourceRecord)
        {
            using TargetValueSeq = typename KinematicSnapshot::AttributeTypeList;

            using acclib::meta::IndexSweep;
            IndexSweep<TargetValueSeq, TransferAttribute<boost::mpl::_1>> derive;
            derive(worker, idCounter, *this, sourceRecord);
        }

        template<typename T_ForeignPageType, typename T_ForeignValueSeq>
        HOST_DEVICE_INLINE KinematicSnapshot& operator=(acclib::KinematicSnapshot<T_ForeignPageType, T_ForeignValueSeq> const& other)
        {
            using UniqueInTargetSeq = mp_set_difference<AttributeTypeList, T_ForeignValueSeq>;

            static_assert(
                acclib::mp_size<UniqueInTargetSeq>::value == 0u,
                "Source particle is not providing all attributes required to update the destination particle.");

            using acclib::meta::IndexSweep;
            IndexSweep<AttributeTypeList, CopyValueTag<boost::mpl::_1>> copy;
            copy(*this, other);
            return *this;
        }
    };

    namespace traits
    {
        template<typename T_Key, typename T_PageType, typename T_AttributeTypeList>
        struct TagPresence<acclib::KinematicSnapshot<T_PageType, T_AttributeTypeList>, T_Key>
        {
        private:
            using ParticleRef = acclib::KinematicSnapshot<T_PageType, T_AttributeTypeList>;
            using AttributeTypeList = typename ParticleRef::AttributeTypeList;

        public:
            using ResolvedAliasKey = typename LookupKeyByAlias<AttributeTypeList, T_Key>::type;

            using type = mp_contains<AttributeTypeList, ResolvedAliasKey>;
        };

        template<typename T_Key, typename T_PageType, typename T_AttributeTypeList>
        struct FlagPresence<acclib::KinematicSnapshot<T_PageType, T_AttributeTypeList>, T_Key> : public FlagPresence<T_PageType, T_Key>
        {
        };

        template<typename T_Key, typename T_PageType, typename T_AttributeTypeList>
        struct FlagTypeLookup<acclib::KinematicSnapshot<T_PageType, T_AttributeTypeList>, T_Key>
            : public FlagTypeLookup<T_PageType, T_Key>
        {
        };

    }

    namespace particles
    {
        namespace operations
        {
            namespace detail
            {
                template<typename T_RemovalSeq, typename T_PageType, typename T_AttributeTypeList>
                struct DropAttributes<T_RemovalSeq, acclib::KinematicSnapshot<T_PageType, T_AttributeTypeList>>
                {
                    using PageType = T_PageType;
                    using AttributeTypeList = T_AttributeTypeList;
                    using ParticleRef = acclib::KinematicSnapshot<PageType, AttributeTypeList>;
                    using RemovalSeq = T_RemovalSeq;

                    using ExpandedListToDrop = typename ExpandAliases<
                        RemovalSeq,
                        AttributeTypeList,
                        faultPolicies::ReturnValue>::type;
                    using ReducedValueSeq = typename DropFromList<AttributeTypeList, ExpandedListToDrop>::type;
                    using ResultType = acclib::KinematicSnapshot<PageType, ReducedValueSeq>;

                    HOST_DEVICE_INLINE
                    ResultType operator()(ParticleRef const& particle)
                    {
                        return ResultType(particle);
                    };
                };

            }
        }
    }

}
