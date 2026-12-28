
#pragma once

#include "acclib/identifier/identifier.hpp"
#include "acclib/particles/IdAllocator.hpp"
#include "acclib/preprocFunctions.hpp"
#include "acclib/traits/TagPresence.hpp"
#include "acclib/types.hpp"

#include <acclib/traits/AliasUnwrap.hpp>

#include <string>

namespace acclib::particles::identifier
{
    struct ValueCopier
    {
        template<typename T_TagKey, typename T_ParticleRecord>
        constexpr auto operator()(T_TagKey const identifier, T_ParticleRecord const& sourceRecord) const
        {
            return sourceRecord[identifier];
        }
    };

    struct ValueCopyOrInitializer
    {
        template<typename T_Executor, typename T_TagKey, typename T_SrcParticleRecord>
        constexpr auto operator()(
            T_Executor const& worker,
            IdCounter& idCounter,
            T_TagKey const identifier,
            T_SrcParticleRecord const& sourceRecord) const
        {
            using ResolvedAttrType = typename acclib::traits::AliasUnwrap<T_TagKey>::type;
            if constexpr(acclib::traits::TagPresence<T_SrcParticleRecord, T_TagKey>::type::value)
                return ResolvedAttrType{}.duplicateValue(identifier, sourceRecord);
            else
                return ResolvedAttrType{}.makeInitialValue(worker, idCounter);
        }
    };

    struct ValueInitializer
    {
        template<typename T_Executor, typename T_TagKey, typename T_ParticleRecord>
        constexpr auto operator()(
            T_Executor const& worker,
            IdCounter& idCounter,
            T_TagKey const identifier,
            T_ParticleRecord const&) const
        {
            using ResolvedAttrType = typename acclib::traits::AliasUnwrap<T_TagKey>::type;
            return ResolvedAttrType{}.makeInitialValue(worker, idCounter);
        }
    };
}


#define value_slot_callable(in_value_type, name, seedCallable, duplicateCallable, computeCallable)                                 \
    identifier(                                                                                                       \
        name, using type = in_value_type;                                                                                   \
                                                                                                                      \
        template<typename T_TagKey, typename T_SrcParticleRecord>                                                   \
        constexpr type duplicateValue(T_TagKey const attrKey, T_SrcParticleRecord const& sourceRecord) const {             \
            auto const func = ACCLIB_REMOVE_BRACKETS duplicateCallable;                                                      \
            return func(attrKey, sourceRecord);                                                                         \
        } template<typename T_Executor, typename T_TagKey, typename T_SrcParticleRecord>                              \
        constexpr type computeValue(                                                                                   \
            T_Executor const& worker,                                                                                   \
            acclib::IdCounter& idCounter,                                                                                \
            T_TagKey const attrKey,                                                                                \
            T_SrcParticleRecord const& sourceRecord) const {                                                             \
            auto const func = ACCLIB_REMOVE_BRACKETS computeCallable;                                                    \
            return func(worker, idCounter, attrKey, sourceRecord);                                                          \
        } template<typename T_Executor>                                                                                 \
        constexpr type makeInitialValue(T_Executor const& worker, acclib::IdCounter& idCounter) const {                           \
            auto const func = ACCLIB_REMOVE_BRACKETS seedCallable;                                                      \
            return func(worker, idCounter);                                                                               \
        } static std::string getName() { return std::string(#name); })

#define value_slot(in_value_type, name, ...)                                                                          \
    identifier(                                                                                                       \
        name, using type = in_value_type; template<typename T_TagKey, typename T_SrcParticleRecord>                       \
        constexpr type duplicateValue(T_TagKey const attrKey, T_SrcParticleRecord const& sourceRecord)                     \
            const { return sourceRecord[attrKey]; } template<typename T_Executor>                                         \
            constexpr type makeInitialValue(T_Executor const&, acclib::IdCounter&) const {                                    \
                return sampleField();                                                                                    \
            } template<typename T_Executor, typename T_TagKey, typename T_SrcParticleRecord>                          \
            constexpr type computeValue(                                                                               \
                T_Executor const& worker,                                                                               \
                acclib::IdCounter& idCounter,                                                                            \
                T_TagKey const attrKey,                                                                            \
                T_SrcParticleRecord const& sourceRecord) const {                                                         \
                return acclib::particles::identifier::ValueCopyOrInitializer{}(worker, idCounter, attrKey, sourceRecord);            \
            } static constexpr type sampleField() { return __VA_ARGS__; } static std::string getName() {                 \
                return std::string(#name);                                                                            \
            })
