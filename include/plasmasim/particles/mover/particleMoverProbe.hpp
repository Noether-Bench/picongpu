
#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/math/operation.hpp>
#include <acclib/particles/operations/DropAttributes.hpp>
#include <acclib/traits/TagPresence.hpp>

namespace plasmasim
{
    namespace particleMoverProbe
    {
        template<typename T_ValueOp = acclib::math::operation::Assign, typename T_WrappedPush = void>
        struct ParticleMover
        {
            using WrappedPush = T_WrappedPush;

            using LowerHalo = typename WrappedPush::LowerHalo;
            using UpperHalo = typename WrappedPush::UpperHalo;

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const bFieldSampler,
                T_EFieldSampler const eFieldSampler,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const currentStep)
            {
                using RecordsB = typename acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type;
                using RecordsE = typename acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type;

                T_ValueOp sampleCombiner;
                auto const bFieldScale = bFieldSampler(pos);
                auto const eFieldScale = eFieldSampler(pos);

                if constexpr(RecordsB::value)
                    sampleCombiner(particle[fieldSampleB_], bFieldScale);
                if constexpr(RecordsE::value)
                    sampleCombiner(particle[fieldSampleE_], eFieldScale);

                WrappedPush wrappedPush;
                auto particleWithoutProbe = acclib::particles::operations::withoutAttributes<MakeList_t<fieldSampleB, fieldSampleE>>(particle);
                wrappedPush(bFieldSampler, eFieldSampler, particleWithoutProbe, pos, currentStep);
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::GetPropertyTree<WrappedPush> propertyList;
                propertyList["param"] = "moving probe";
                return propertyList;
            }
        };

        template<typename T_ValueOp>
        struct ParticleMover<T_ValueOp, void>
        {
            using LowerHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;
            using UpperHalo = typename acclib::math::CT::make_IntFilled<spatialDims, 0>::type;

            template<typename T_EFieldSampler, typename T_BFieldSampler, typename T_ParticleRef, typename T_Location>
            HOST_DEVICE_INLINE void operator()(
                T_BFieldSampler const bFieldSampler,
                T_EFieldSampler const eFieldSampler,
                T_ParticleRef& particle,
                T_Location& pos,
                uint32_t const)
            {
                using RecordsB = typename acclib::traits::TagPresence<T_ParticleRef, fieldSampleB>::type;
                using RecordsE = typename acclib::traits::TagPresence<T_ParticleRef, fieldSampleE>::type;

                T_ValueOp sampleCombiner;
                auto const bFieldScale = bFieldSampler(pos);
                if constexpr(RecordsB::value)
                    sampleCombiner(particle[fieldSampleB_], bFieldScale);
                auto const eFieldScale = eFieldSampler(pos);
                if constexpr(RecordsE::value)
                    sampleCombiner(particle[fieldSampleE_], eFieldScale);
            }

            static acclib::traits::PropertyTree describeProperties()
            {
                acclib::traits::PropertyTree propertyList("name", "other");
                propertyList["param"] = "static probe";
                return propertyList;
            }
        };
    }
}
