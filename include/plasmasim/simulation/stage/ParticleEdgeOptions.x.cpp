

#include "plasmasim/simulation/stage/ParticleEdgeOptions.hpp"

#include "plasmasim/defines.hpp"
#include "plasmasim/particles/SpeciesBuffer.hpp"
#include "plasmasim/particles/boundary/Kind.hpp"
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
            namespace
            {
                template<typename T_ParticleGroup>
                class SpeciesEdgeOptions
                {
                public:
                    SpeciesEdgeOptions() : prefix(T_ParticleGroup::PageType::getName())
                    {
                    }

                    void operator()(po::options_description& desc)
                    {
                        auto example = std::string{"example: --" + prefix + "_boundary absorbing periodicFlags"};
                        if constexpr(spatialDims == 3)
                            example += " reflecting";
                        desc.add_options()(
                            (prefix + "_boundary").c_str(),
                            po::value<std::vector<std::string>>(&(settings().kindLabels))->multitoken(),
                            std::string(
                                "Boundary kinds for species '" + prefix
                                + "' for each axis. "
                                  "Supported values: default (matching --periodicFlags values), periodicFlags, absorbing, "
                                  "reflecting, thermal\n"
                                + example)
                                .c_str());
                        desc.add_options()(
                            (prefix + "_boundaryOffset").c_str(),
                            po::value<std::vector<int32_t>>(&(settings().offsets))->multitoken(),
                            std::string(
                                "Boundary offsets inwards from global domain boundary for species '" + prefix
                                + "' for each axis. "
                                  "CyclicEdge boundaries only allow 0 offsets, other kinds support non-negative offsets")
                                .c_str());
                        desc.add_options()(
                            (prefix + "_boundaryTemperature").c_str(),
                            po::value<std::vector<scalar_X>>(&(settings().temperatures_keV))->multitoken(),
                            std::string(
                                "Boundary edgeTemperatures (only affects thermal boundaries) for species '" + prefix
                                + "' for each axis, in keV.")
                                .c_str());
                    }

                    void operator()()
                    {
                        static bool needsValidation = true;
                        if(!needsValidation)
                            return;

                        needsValidation = false;
                        ACCLIB_VERIFY_MSG(
                            settings().kindLabels.size() <= 3,
                            std::string("Invalid number of particle boundary kinds for species '") + prefix
                                + "'.");
                        ACCLIB_VERIFY_MSG(
                            settings().offsets.size() <= 3,
                            std::string("Invalid number of particle boundary offsets for species '") + prefix
                                + "'.");
                        ACCLIB_VERIFY_MSG(
                            settings().temperatures_keV.size() <= 3,
                            std::string("Invalid number of particle boundary edgeTemperatures for species '") + prefix
                                + "'.");

                        for(uint32_t d = 0; d < spatialDims; d++)
                        {
                            auto const axisErrorLabel
                                = std::string{"for species '" + prefix + "' and axis " + std::to_string(d)};
                            auto const reportIncompatibleKind = [&axisErrorLabel](std::string const& reason)
                            { throw std::runtime_error("Boundary kind " + axisErrorLabel + reason); };
                            int32_t offset = settings().offsets[d];
                            if(offset < 0)
                                throw std::runtime_error(
                                    "Negative boundary offset " + axisErrorLabel + " is not supported");
                            T_ParticleGroup::boundaryConfig()[d].offset = offset;
                            scalar_X temperature = settings().temperatures_keV[d];
                            if(temperature < 0.0_X)
                                throw std::runtime_error(
                                    "Negative boundary temperature " + axisErrorLabel + " is not supported");
                            T_ParticleGroup::boundaryConfig()[d].temperature = temperature;

                            auto const selectedKind = settings().kindLabels[d];
                            if(selectedKind == "reflecting")
                            {
                                if(T_ParticleGroup::boundaryConfig()[d].kind == particles::boundary::Kind::CyclicEdge)
                                    reportIncompatibleKind(" is not compatible with --periodicFlags value");
                                T_ParticleGroup::boundaryConfig()[d].kind = particles::boundary::Kind::Bounce;
                            }
                            if(selectedKind == "thermal")
                            {
                                if(T_ParticleGroup::boundaryConfig()[d].kind == particles::boundary::Kind::CyclicEdge)
                                    reportIncompatibleKind(" is not compatible with --thermal value");
                                T_ParticleGroup::boundaryConfig()[d].kind = particles::boundary::Kind::Reinject;
                            }
                            if(selectedKind == "periodicFlags")
                            {
                                if(T_ParticleGroup::boundaryConfig()[d].kind != particles::boundary::Kind::CyclicEdge)
                                    reportIncompatibleKind(" is not compatible with --periodicFlags value");
                            }
                            if(selectedKind == "absorbing")
                            {
                                if(T_ParticleGroup::boundaryConfig()[d].kind
                                   != particles::boundary::Kind::Sink)
                                    reportIncompatibleKind(" is not compatible with --periodicFlags value");
                            }
                            if((T_ParticleGroup::boundaryConfig()[d].kind == particles::boundary::Kind::CyclicEdge)
                               && (offset != 0))
                                throw std::runtime_error(
                                    "CyclicEdge boundary kind " + axisErrorLabel + " must have 0 boundaryOffset");
                        }
                    }

                private:
                    struct EdgeSettings
                    {
                        std::vector<std::string> kindLabels = std::vector<std::string>(spatialDims, "default");
                        std::vector<int32_t> offsets = std::vector<int32_t>(spatialDims, 0);
                        std::vector<scalar_X> temperatures_keV = std::vector<scalar_X>(spatialDims, 0.0_X);
                    };

                    static EdgeSettings& settings()
                    {
                        static EdgeSettings perSpecies;
                        return perSpecies;
                    }

                    std::string prefix;
                };

            }

            void ParticleEdgeOptions::declareOptions(boost::program_options::options_description& desc)
            {
                using PushableSpecies =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, particleMover<>>::type;
                meta::IndexSweep<PushableSpecies, SpeciesEdgeOptions<boost::mpl::_1>> forEachSpeciesOptions;
                forEachSpeciesOptions(desc);
            }

            void ParticleEdgeOptions::init()
            {
                using PushableSpecies =
                    typename acclib::particles::traits::SpeciesByFlag<AllSpeciesList, particleMover<>>::type;
                meta::IndexSweep<PushableSpecies, SpeciesEdgeOptions<boost::mpl::_1>> forEachSpeciesOptions;
                forEachSpeciesOptions();
            }
        }
    }
}
