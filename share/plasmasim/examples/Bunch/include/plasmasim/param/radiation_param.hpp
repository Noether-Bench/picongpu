

#pragma once


#define CODE_VERBOSE_EMISSION 3

#include "plasmasim/algorithms/LorentzFactor_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/plugins/farFieldEmission/VectorAliases.hpp"
#include "plasmasim/plugins/farFieldEmission/debug/PlasmaSimVerboseLogRadiation.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace uniform_frequencies
            {
                namespace SI
                {
                    constexpr scalar_64 freq_min = 0.0;
                    constexpr scalar_64 freq_max = 5.8869e17;
                }

                constexpr unsigned int num_freq_samples = 1024;
            }

            namespace log_spaced_frequencies
            {
                namespace SI
                {
                    constexpr scalar_64 freq_min = 1.0e14;
                    constexpr scalar_64 freq_max = 1.0e17;
                }

                constexpr unsigned int num_freq_samples = 2048;
            }

            namespace tabulated_frequencies
            {
                constexpr char const* tablePath = "/path/to/frequency.list";
                constexpr unsigned int num_freq_samples = 2048;
            }


            namespace emission_sampling = uniform_frequencies;

            namespace emissionBandLimit
            {
                constexpr scalar_32 BandLimitFraction = 0.5;
            }



            namespace emissionFormFactor_CIC_3D
            {
            }

            namespace emissionFormFactor_TSC_3D
            {
            }

            namespace emissionFormFactor_PCS_3D
            {
            }

            namespace emissionFormFactor_CIC_1Dy
            {
            }

            namespace emissionFormFactor_Gauss_spherical
            {
            }

            namespace emissionFormFactor_Gauss_cell
            {
            }

            namespace emissionFormFactor_incoherent
            {
            }

            namespace emissionFormFactor_coherent
            {
            }

#ifndef PARAM_RAD_EMITTER_SHAPE
#    define PARAM_RAD_EMITTER_SHAPE emissionFormFactor_Gauss_spherical
#endif
            namespace emissionFormFactor = PARAM_RAD_EMITTER_SHAPE;



            namespace parameters
            {
                constexpr unsigned int num_observers = 128;

            }

            struct LorentzCutoffFunctor
            {
                static constexpr scalar_X emissionLorentzCutoff = 3.0;

                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
                {
                    if(plasmasim::gamma<scalar_X>(
                           particle[plasmasim::momentum_],
                           plasmasim::traits::attribute::particleMassOf(particle[plasmasim::weighting_], particle))
                       >= emissionLorentzCutoff)
                        particle[plasmasim::emissionMask_] = true;
                }
            };

            using EmissionParticleFilter = plasmasim::particles::manipulators::generic::Free<LorentzCutoffFunctor>;




#ifndef PARAM_RAD_APODIZATION
#    define PARAM_RAD_APODIZATION emissionTaperNone
#endif
            namespace emissionTaperTriangle
            {
            }

            namespace emissionTaperHamming
            {
            }

            namespace emissionTaperTriplet
            {
            }

            namespace emissionTaperGauss
            {
            }

            namespace emissionTaperNone
            {
            }

            namespace emissionTaper = PARAM_RAD_APODIZATION;

        }
    }
}
