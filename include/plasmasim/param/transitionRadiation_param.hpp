
#pragma once

#define CODE_VERBOSE_EMISSION 3

#include "plasmasim/algorithms/LorentzFactor_iface.hpp"
#include "plasmasim/particles/manipulators/particleActions_iface.hpp"
#include "plasmasim/plugins/farFieldEmission/debug/PlasmaSimVerboseLogRadiation.hpp"
#include "plasmasim/traits/attribute/MassAccessor.hpp"

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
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
        }

        namespace transitionEmission
        {
            namespace uniformFrequencies
            {
                namespace SI
                {
                    constexpr scalar_64 freqMin = 0.0;
                    constexpr scalar_64 freqMax = 1.06e16;
                }

                constexpr unsigned int numFreqSamples = 512;

            }

            namespace logSpacedFrequencies
            {
                namespace SI
                {
                    constexpr scalar_64 freqMin = 1.0e13;
                    constexpr scalar_64 freqMax = 1.0e17;
                }

                constexpr unsigned int numFreqSamples = 256;

            }

            namespace tabulatedFrequencies
            {
                constexpr char tablePath[] = "/path/to/frequency_list";
                constexpr unsigned int numFreqSamples = 512;

            }


            namespace freqGrids = logSpacedFrequencies;



            namespace gaussSphereFormModel = ::plasmasim::plugins::farFieldEmission::emissionFormFactor_Gauss_spherical;


            namespace parameters
            {
                constexpr unsigned int numAzimuth = 128;
                constexpr unsigned int numPolar = 128;
                constexpr unsigned int numObservers = numAzimuth * numPolar;

                constexpr scalar_64 polarMin = 0.0;
                constexpr scalar_64 polarMax = plasmasim::PI;

                constexpr scalar_64 azimuthMin = 0.0;
                constexpr scalar_64 azimuthMax = 2 * plasmasim::PI;
            }

            struct LorentzCutoffFunctor
            {
                static constexpr scalar_X lorentzCutoff = 5.0;

                template<typename T_ParticleRef>
                HOST_DEVICE_INLINE void operator()(T_ParticleRef& particle)
                {
                    if(plasmasim::gamma<scalar_X>(
                           particle[plasmasim::momentum_],
                           plasmasim::traits::attribute::particleMassOf(particle[plasmasim::weighting_], particle))
                       >= lorentzCutoff)
                        particle[plasmasim::transitionEmissionMask_] = true;
                }
            };

            using LorentzCutoffFilter = plasmasim::particles::manipulators::generic::Free<LorentzCutoffFunctor>;

            HOST_DEVICE_INLINE vec3_X detectorDirection(int const detector_id_extern)
            {
                int const polarIndex = detector_id_extern / parameters::numAzimuth;

                plasmasim::scalar_64 const polarStep
                    = (parameters::numPolar > 1)
                          ? (parameters::polarMax - parameters::polarMin) / (parameters::numPolar - 1.0)
                          : 0.0;

                plasmasim::scalar_64 const theta = polarIndex * polarStep + parameters::polarMin;

                int const azimuthIndex = detector_id_extern % parameters::numAzimuth;

                plasmasim::scalar_64 const azimuthStep
                    = (parameters::numAzimuth > 1) ? (parameters::azimuthMax - parameters::azimuthMin) / (parameters::numAzimuth - 1.0)
                                             : 0.0;

                plasmasim::scalar_64 const phi = azimuthIndex * azimuthStep - parameters::azimuthMin;

                plasmasim::scalar_32 sinDouble;
                plasmasim::scalar_32 cosDouble;
                plasmasim::scalar_32 sinPolar;
                plasmasim::scalar_32 cosPolar;
                acclib::math::sincos(precisionConvert<plasmasim::scalar_32>(phi), sinDouble, cosDouble);
                acclib::math::sincos(precisionConvert<plasmasim::scalar_32>(theta), sinPolar, cosPolar);
                return vec3_X(sinPolar * cosDouble, cosPolar, sinPolar * sinDouble);
            }

        }
    }
}
