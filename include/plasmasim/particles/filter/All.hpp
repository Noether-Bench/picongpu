

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/attribute/FunctionQualifiers.hpp>
#include <acclib/dimensions/NdVector.hpp>

#include <string>

namespace plasmasim
{
    namespace particles
    {
        namespace filter
        {
            namespace acc
            {
                struct All
                {
                    template<typename T_ParticleRef, typename T_Executor>
                    HOST_DEVICE_INLINE bool operator()(T_Executor const&, T_ParticleRef const& particle)
                    {
                        return particle.isHandleLive();
                    }
                };

            }

            struct All
            {
                template<typename T_SpeciesArg>
                struct apply
                {
                    using type = All;
                };

                template<typename T_Executor>
                HOST_DEVICE_INLINE acc::All operator()(T_Executor const& worker, NdVector<spatialDims> const&) const
                {
                    return acc::All{};
                }

                HOST_INLINE static std::string getName()
                {
                    return std::string("all");
                }

                static constexpr bool isRepeatable = true;
            };

        }
    }
}
