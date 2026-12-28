
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"
#include "plasmasim/particles/densityModels/FileDensity.hpp"
#include "plasmasim/particles/param.hpp"

#include <acclib/Environment.hpp>
#include <acclib/meta/IndexSweep.hpp>
#include <acclib/particles/traits/SpeciesByFlag.hpp>

#include <boost/program_options.hpp>

#include <cstdint>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class RuntimeFilePath
            {
            public:
                void declareOptions(po::options_description& desc)
                {
                    forEachSpeciesOptions(desc);
                }

                void init()
                {
                }

            private:
                template<typename T_ParticleGroup>
                class DensityFileOptions
                {
                public:
                    DensityFileOptions() : prefix(T_ParticleGroup::PageType::getName())
                    {
                    }

                    void operator()(po::options_description& desc)
                    {
#if (ENABLE_PARTICLE_MESH_DATA == 1)
                        auto* filename = &speciesProfiles::RuntimeFilePath<T_ParticleGroup>::get();
                        desc.add_options()(
                            (prefix + "_runtimeDensityFile").c_str(),
                            po::value<std::string>(filename),
                            std::string(
                                "Runtime speciesDensity file name for species '" + prefix
                                + "'\n. Only has effect when FileDensityImpl<Param> speciesDensity is used for the species "
                                  "and its Param::filename is empty.\n")
                                .c_str());
#endif
                    }

                private:
                    std::string prefix;
                };

                meta::IndexSweep<AllSpeciesList, DensityFileOptions<boost::mpl::_1>> forEachSpeciesOptions;
            };

        }
    }
}
