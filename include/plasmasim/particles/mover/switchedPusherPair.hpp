
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/HaloOf.hpp"

#include <cstdint>
#include <string>

#include <acclib/math/vector/compile-time/Vector.hpp>

namespace plasmasim
{
    namespace switchedPusherPair
    {
        struct PusherSelectFunctor
        {
            HOST_DEVICE_INLINE uint32_t operator()(uint32_t const currentStep) const;
        };

        template<uint32_t T_handoverStep>
        struct BinaryStepFunctor
        {
            HOST_DEVICE_INLINE constexpr uint32_t operator()(uint32_t const currentStep) const
            {
                return currentStep < T_handoverStep ? 1 : 2;
            }
        };

        template<typename T_EarlyMover, typename T_LateMover, typename T_SwitchPredicate>
        struct ParticleMover
            : public T_EarlyMover
            , T_LateMover
        {
            using PrimaryPusher = T_EarlyMover;
            using SecondaryPusher = T_LateMover;
            using PusherSelectFunctor = T_SwitchPredicate;

            using LowerHalo = typename acclib::math::CT::max<
                typename traits::LowerExtentOf<PrimaryPusher>::type,
                typename traits::LowerExtentOf<SecondaryPusher>::type>::type;
            using UpperHalo = typename acclib::math::CT::max<
                typename traits::UpperExtentOf<PrimaryPusher>::type,
                typename traits::UpperExtentOf<SecondaryPusher>::type>::type;

            HOST_DEVICE_INLINE static uint32_t selectPusherIndex(uint32_t const currentStep)
            {
                return PusherSelectFunctor{}(currentStep);
            }

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const bFieldSampler,
                T_EFieldSampler const eFieldSampler,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const currentStep) const
            {
                auto const pusherSelection = selectPusherIndex(currentStep);
                if(pusherSelection == 1)
                    PrimaryPusher::operator()(bFieldSampler, eFieldSampler, particle, pos, currentStep);
                else if(pusherSelection == 2)
                    SecondaryPusher::operator()(bFieldSampler, eFieldSampler, particle, pos, currentStep);
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                auto primaryProperty = PrimaryPusher::describeProperties();
                auto secondaryProperty = SecondaryPusher::describeProperties();
                acclib::traits::PropertyTree propertyList(
                    "name",
                    std::string("Composite of ") + primaryProperty["name"].value + " and "
                        + secondaryProperty["name"].value);
                return propertyList;
            }
        };

    }
}
