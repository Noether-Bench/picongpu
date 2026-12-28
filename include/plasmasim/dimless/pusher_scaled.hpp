
#pragma once

#include "plasmasim/algorithms/LorentzFactor.hpp"
#include "plasmasim/algorithms/MomentumVelocity.hpp"
#include "plasmasim/particles/mover/particlePusherConstantField.hpp"
#include "plasmasim/particles/mover/particlePusherRotation.hpp"
#include "plasmasim/particles/mover/switchedPusherPair.hpp"
#include "plasmasim/particles/mover/ballisticPusher.hpp"
#include "plasmasim/particles/mover/particleMoverRelativistic.hpp"
#include "plasmasim/particles/mover/lightSpeedPusher.hpp"
#include "plasmasim/particles/mover/particleMoverProbe.hpp"
#include "plasmasim/particles/mover/radiationReactionPusher.hpp"
#include "plasmasim/particles/mover/particleMoverCrossField.hpp"

#include <acclib/math/operation.hpp>

namespace plasmasim
{
    namespace particles
    {
        namespace mover
        {
            struct Acceleration : public particlePusherConstantField::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct RotatePusher : public particlePusherRotation::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct Vay : public particleMoverCrossField::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct VolumePusher : public particleMoverRelativistic::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct Free : public ballisticPusher::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct LightspeedPusher : public lightSpeedPusher::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct RadiationReactionPusher : public radiationReactionPusher::ParticleMover<MomentumVelocity, LorentzFactor<>>
            {
            };

            struct FieldReadPusher
                : public particleMoverProbe::ParticleMover<acclib::math::operation::Assign, particleMoverProbe::NullMover>
            {
            };

            template<typename T_EarlyMover, typename T_LateMover, typename T_SwitchPredicate>
            struct Composite : public switchedPusherPair::ParticleMover<T_EarlyMover, T_LateMover, T_SwitchPredicate>
            {
            };

            template<uint32_t T_handoverStep>
            struct TimedSwitchFunctor
                : public switchedPusherPair::BinaryStepFunctor<T_handoverStep>
            {
            };

        }
    }
}
