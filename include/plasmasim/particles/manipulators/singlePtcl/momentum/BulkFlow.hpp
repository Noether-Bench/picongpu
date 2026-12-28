

#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

namespace plasmasim
{
    namespace particles
    {
        namespace manipulators
        {
            namespace singlePtcl
            {
                namespace acc
                {
                    template<typename T_ParamHolder, typename T_ValueOp>
                    struct BulkFlow : private T_ValueOp
                    {
                        template<typename T_ParticleRef>
                        HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
                        {
                            using ParamBase = T_ParamHolder;
                            using ValueOperation = T_ValueOp;

                            scalar_X const particleWeight = particle[weighting_];
                            scalar_X const weightedMass = plasmasim::traits::attribute::particleMassOf(particleWeight, particle);

                            scalar_64 const lorentzFactor = ParamBase::gamma;

                            scalar_64 const initialBeta = math::sqrt(1.0 - 1.0 / (lorentzFactor * lorentzFactor));

                            vec3_X const flowDirection = ParamBase::flowDirection;
                            vec3_X const unitDirection = flowDirection / acclib::math::euclideanNorm(flowDirection);

                            vec3_X const mom(
                                unitDirection
                                * scalar_X(
                                    lorentzFactor * initialBeta * scalar_64(weightedMass)
                                    * scalar_64(sim.scaledUnits.getLightVelocity())));

                            ValueOperation::operator()(particle[momentum_], mom);
                        }
                    };

                }
            }
        }
    }
}
