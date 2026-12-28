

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
                    constexpr scalar_64 freq_max = 1.06e16;
                }

                constexpr unsigned int num_freq_samples = 1024;
            }

            namespace log_spaced_frequencies
            {
                namespace SI
                {
                    constexpr scalar_64 plasma_angular_freq = 1.78e14;
                    constexpr scalar_64 freq_min = 0.1 * plasma_angular_freq;
                    constexpr scalar_64 freq_max = 200 * plasma_angular_freq;
                }

                constexpr unsigned int num_freq_samples = 1024;
            }

            namespace tabulated_frequencies
            {
                constexpr char const* tablePath = "/path/to/frequency.list";
                constexpr unsigned int num_freq_samples = 2048;
            }


            namespace emission_sampling = log_spaced_frequencies;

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

            namespace emissionFormFactor = emissionFormFactor_Gauss_spherical;



            namespace parameters
            {
                constexpr unsigned int num_observers = 256;

            }

            struct LorentzCutoffFunctor
            {
                static constexpr scalar_X emissionLorentzCutoff = 5.0;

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

            namespace emissionTaper = emissionTaperTriangle;

        }
    }
}
