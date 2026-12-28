
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    pragma once

namespace plasmasim
{
    namespace fields
    {
        namespace injectedFieldModule
        {
            namespace profiles
            {
                namespace defaults
                {
                    struct SampledFieldPulseParam
                    {
                        static constexpr char const* filename = "/path/to/file%T.bp5";

                        static constexpr uint32_t iteration = 0;

                        static constexpr char const* eFieldMeshName = "E";

                        using dataType = double;

                        static constexpr char const* polarisationAxisLabel = "x";
                        static constexpr char const* propagationAxisLabel = "z";

                        static constexpr scalar_64 HEADING_X = 0.0;
                        static constexpr scalar_64 HEADING_Y = 1.0;
                        static constexpr scalar_64 HEADING_Z = 0.0;

                        static constexpr scalar_64 POLARISATION_VECTOR_X = 1.0;
                        static constexpr scalar_64 POLARISATION_VECTOR_Y = 0.0;
                        static constexpr scalar_64 POLARISATION_VECTOR_Z = 0.0;

                        static constexpr scalar_64 ONSET_TIME_OFFSET_SI = 0.0;
                    };
                }

                template<typename T_Settings = defaults::SampledFieldPulseParam>
                struct SampledFieldPulse;
            }
        }
    }
}

#endif
