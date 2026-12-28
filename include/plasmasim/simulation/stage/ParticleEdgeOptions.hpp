
#pragma once

#include <boost/program_options.hpp>

namespace plasmasim
{
    namespace simulation
    {
        namespace stage
        {
            class ParticleEdgeOptions
            {
            public:
                void declareOptions(boost::program_options::options_description& desc);

                void init();
            };

        }
    }
}
