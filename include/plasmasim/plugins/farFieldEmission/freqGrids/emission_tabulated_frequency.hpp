
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/logging.hpp"
#include "plasmasim/plugins/farFieldEmission/debug/PlasmaSimVerboseLogRadiation.hpp"
#include "plasmasim/plugins/farFieldEmission/param.hpp"

#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdio>
#include <fstream>
#include <memory>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            namespace tabulated_frequencies
            {
                class FrequencyFunctor
                {
                public:
                    using ValueViewType = GridStore<scalar_X, 1U>::FieldViewType;

                    FrequencyFunctor(void) = default;

                    template<typename T>
                    FrequencyFunctor(T frequency_source)
                    {
                        this->frequency_dev_view = frequency_source->getDeviceStore().getAccessor();
                        this->frequency_host_view = frequency_source->getHostStore().getAccessor();
                    }

                    DEVICE_INLINE scalar_X operator()(unsigned int const ID)
                    {
                        return (ID < emission_sampling::num_freq_samples) ? frequency_dev_view[ID] : 0.0;
                    }

                    HOST_INLINE scalar_X get(unsigned int const ID)
                    {
                        return (ID < emission_sampling::num_freq_samples) ? frequency_host_view[ID] : 0.0;
                    }

                private:
                    ValueViewType frequency_dev_view;
                    ValueViewType frequency_host_view;
                };

                class InitFrequencyFunctor
                {
                public:
                    InitFrequencyFunctor(void) = default;

                    using ValueViewType = GridStore<plasmasim::scalar_X, 1U>::FieldViewType;

                    HOST_INLINE void Init(std::string const path)
                    {
                        frequencyStore = std::make_unique<GridStore<scalar_X, AXES1>>(NdVector<AXES1>(num_freq_samples));


                        ValueViewType frequencyView = frequencyStore->getHostStore().getAccessor();

                        std::ifstream frequencyTableStream(path.c_str());
                        unsigned int i;

                        printf("freq: %s\n", path.c_str());

                        if(!frequencyTableStream)
                        {
                            throw std::runtime_error(
                                std::string("The farFieldEmission-frequency-file ") + path
                                + std::string(" could not be found.\n"));
                        }


                        for(i = 0; i < num_freq_samples && !frequencyTableStream.eof(); ++i)
                        {
                            frequencyTableStream >> frequencyView[i];
                            if(frequencyTableStream.bad())
                            {
                                throw std::runtime_error(
                                    std::string("Error while reading the farFieldEmission-frequency-file ") + path
                                    + std::string(".\n"));
                            }
                            log<PlasmaSimVerboseRadiation::MODEL_EVENTS>("freq: %1% \t %2%") % i % frequencyView[i];
                            frequencyView[i] *= sim.unit.time();
                        }

                        if(i != num_freq_samples)
                        {
                            throw std::runtime_error(
                                std::string(
                                    "The number of freqGrids in the list and the "
                                    "number of freqGrids in the parameters differ.\n"));
                        }

                        frequencyStore->copyHostToDevice();
                    }

                    FrequencyFunctor makeFunctor(void)
                    {
                        return {frequencyStore.get()};
                    }

                private:
                    std::unique_ptr<GridStore<scalar_X, AXES1>> frequencyStore;
                };


            }
        }
    }
}
