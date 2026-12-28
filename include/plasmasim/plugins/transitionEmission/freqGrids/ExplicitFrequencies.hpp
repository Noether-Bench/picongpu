
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/transitionEmission/param.hpp"

#include <acclib/memory/buffers/GridStore.hpp>

#include <cstdio>
#include <fstream>
#include <memory>

namespace plasmasim
{
    namespace plugins
    {
        namespace transitionEmission
        {
            namespace tabulatedFrequencies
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

                    HOST_DEVICE_INLINE scalar_X operator()(unsigned int const ID)
                    {
                        return (ID < freqGrids::numFreqSamples) ? frequency_dev_view[ID] : 0.0;
                    }

                    HOST_INLINE scalar_X get(unsigned int const ID)
                    {
                        return (ID < freqGrids::numFreqSamples) ? frequency_host_view[ID] : 0.0;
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
                        frequencyStore = std::make_unique<GridStore<scalar_X, AXES1>>(NdVector<AXES1>(numFreqSamples));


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


                        for(i = 0; i < numFreqSamples && !frequencyTableStream.eof(); ++i)
                        {
                            frequencyTableStream >> frequencyView[i];
                            log<plugins::farFieldEmission::PlasmaSimVerboseRadiation::MODEL_EVENTS>("freq: %1% \t %2%") % i
                                % frequencyView[i];
                            frequencyView[i] *= sim.unit.time();
                        }

                        if(i != numFreqSamples)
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

                HOST_INLINE
                std::string toParameterString()
                {
                    std::string params = std::string("list\t");
                    params += std::string(tablePath) + std::string("\t");
                    return params;
                }

            }
        }
    }
}
