

#pragma once

namespace plasmasim
{
    struct particleMoverAccelerationParam
    {

        static constexpr scalar_64 PEAK_FIELDx_SI = 0.0;

        static constexpr scalar_64 PEAK_FIELDy_SI = -1.e11;

        static constexpr scalar_64 PEAK_FIELDz_SI = 0.0;

        static constexpr scalar_64 PUSH_DURATION_SI = 10000.0 * ::plasmasim::sim.si.getStepSize();
    };

    namespace particleMoverCrossField
    {
        namespace sqrt_CrossField = doublePrecision;
    }

    namespace particleMoverRelativistic
    {
        namespace sqrt_Relativistic = doublePrecision;
    }

    namespace particleMoverTrajectory
    {
        enum TrajectorySchemeType
        {
            LINEAR = 1u,
            HIGHER_ORDER = 2u
        };

        constexpr TrajectorySchemeType TrajectoryScheme = LINEAR;

    }

    namespace particles
    {
        namespace mover
        {
            struct VolumePusher;
            struct Vay;
            struct RotatePusher;
            struct LightspeedPusher;
            struct Acceleration;
            struct Free;
            struct FieldReadPusher;
            struct RadiationReactionPusher;
            template<typename T_EarlyMover, typename T_LateMover, typename T_SwitchPredicate>
            struct Composite;
            template<uint32_t T_handoverStep>
            struct TimedSwitchFunctor;
        }
    }

    namespace particleMoverProbe
    {
        using NullMover = void;
    }

}
