
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/fields/EmFieldSolver/SolverList.hpp"
#    include "plasmasim/fields/sponge.hpp"
#    include "plasmasim/fields/smoothing/CurrentSmoother.hpp"
#    include "plasmasim/plugins/common/particleMeshDataVersion_iface.hpp"
#    include "plasmasim/plugins/common/textHelpers.hpp"
#    include "plasmasim/plugins/openPMD/openPMDWriter_iface.hpp"
#    include "plasmasim/simulation/stage/AmbientFieldStage.hpp"
#    include "plasmasim/traits/BaseUnitIndex.hpp"

#    include <acclib/Environment.hpp>

#    include <list>
#    include <sstream>
#    include <string>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;

        namespace metaWriters
        {
            inline void writeAllSpeciesMeta(::openPMD::Series& series, uint32_t currentStep)
            {
                if constexpr(!acclib::mp_empty<AllSpeciesList>::value)
                {
                    GetPropertyTree<acclib::mp_front<acclib::mp_push_back<AllSpeciesList, void>>>
                        particleExchangeProps;
                    std::vector<std::string> particleExchangeNames;
                    std::vector<std::string> particleExchangeParams;
                    auto n = ExchangeCount<spatialDims>::value;
                    particleExchangeNames.reserve(n - 1);
                    particleExchangeParams.reserve(n - 1);
                    for(uint32_t i = n - 1; i > 0; --i)
                    {
                        if(X_GROUP_START % i == 0)
                        {
                            particleExchangeNames.push_back(particleExchangeProps[NeighborSideNames()[i]]["name"].value);
                            particleExchangeParams.push_back(
                                particleExchangeProps[NeighborSideNames()[i]]["param"].value);
                        }
                    }

                    ::openPMD::Iteration iteration = series.writeIterations()[currentStep];
                    iteration.setAttribute("particleBoundary", particleExchangeNames);
                    iteration.setAttribute("particleBoundaryParameters", particleExchangeParams);
                }
            }
        }

        struct MetaAttributeWriter
        {
            void operator()(
                ::openPMD::Series& series,
                ::openPMD::Iteration& iteration,
                uint32_t currentStep,
                bool includeFieldMeta = true,
                bool includeParticleMeta = true,
                bool verboseLogging = true)
            {
                if(verboseLogging)
                    log<codeLog::FILE_IO>("openPMD: (begin) write meta attributes.");


                constexpr uint32_t extensionBitMask = 1u;
                series.setOpenPMDextension(extensionBitMask);

                std::string const author = Environment<>::get().RunDescription().getAuthorName();
                if(author.length() > 0)
                {
                    series.setAuthor(author);
                }

                std::string const software("PlasmaSim");

                std::stringstream softwareVersion;
                softwareVersion << PLASMASIM_VERSION_MAJOR << "." << PLASMASIM_VERSION_MINOR << "."
                                << PLASMASIM_VERSION_PATCH;
                if(!std::string(PLASMASIM_VERSION_LABEL).empty())
                    softwareVersion << "-" << PLASMASIM_VERSION_LABEL;
                series.setSoftware(software, softwareVersion.str());

                series.setAttribute("plasmasimIOVersionMajor", plasmasimIOVersionMajor);
                series.setAttribute("plasmasimIOVersionMinor", plasmasimIOVersionMinor);

                if(!series.containsAttribute("date"))
                {
                    std::string const date = helper::getDateString("%F %T %z");
                    series.setDate(date);
                }

                ::openPMD::Container<::openPMD::Mesh>& meshes = iteration.meshes;

                iteration.setDt<scalar_X>(sim.scaledUnits.getStepSize());
                iteration.setTime(scalar_X(currentStep) * sim.scaledUnits.getStepSize());
                iteration.setTimeUnitSI(sim.unit.time());

                if(includeFieldMeta)
                {
                    GetPropertyTree<fields::FieldUpdater> solverProps;
                    std::string const fieldUpdater(solverProps["name"].value);
                    meshes.setAttribute("fieldUpdater", fieldUpdater);

                    if(solverProps.find("param") != solverProps.end())
                    {
                        std::string const solverParamText(solverProps["param"].value);
                        meshes.setAttribute("fieldSolverParameters", solverParamText);
                    }

                    auto& sponge = fields::sponge::FieldEdgeDamping::get();
                    auto absorberProps = sponge.describeProperties();
                    std::vector<std::string> absorberNames;
                    std::vector<std::string> absorberParams;
                    auto n = ExchangeCount<spatialDims>::value;
                    absorberNames.reserve(n - 1);
                    absorberParams.reserve(n - 1);
                    for(uint32_t i = n - 1; i > 0; --i)
                    {
                        if(X_GROUP_START % i == 0)
                        {
                            absorberNames.push_back(absorberProps[NeighborSideNames()[i]]["name"].value);
                            absorberParams.push_back(absorberProps[NeighborSideNames()[i]]["param"].value);
                        }
                    }

                    meshes.setAttribute("fieldBoundary", absorberNames);
                    meshes.setAttribute("fieldBoundaryParameters", absorberParams);
                    DatasetRegistry& dc = Environment<>::get().DatasetRegistry();
                    auto backgroundFieldStage = dc.get<simulation::stage::AmbientFieldStage>("AmbientFieldStage");
                    meshes.setAttribute("BackgroundFieldIncluded", backgroundFieldStage->isIncludedInDumps());
                }

                if(includeParticleMeta)
                {
                    metaWriters::writeAllSpeciesMeta(series, currentStep);

                    GetPropertyTree<fields::currentFilter::CurrentSmoother> currentFilterProps;
                    std::string const currentFilterName(currentFilterProps["name"].value);
                    meshes.setAttribute("currentFilterName", currentFilterName);

                    if(currentFilterProps.find("param") != currentFilterProps.end())
                    {
                        std::string const currentFilterParams(currentFilterProps["param"].value);
                        meshes.setAttribute("currentSmoothingParameters", currentFilterParams);
                    }

                    std::string const chargeFixMethod("none");
                    meshes.setAttribute("chargeFixMethod", chargeFixMethod);
                }

                if(verboseLogging)
                    log<codeLog::FILE_IO>("openPMD: meta: iteration");
                iteration.setAttribute("iteration", currentStep);

                if(verboseLogging)
                    log<codeLog::FILE_IO>("openPMD: meta: sim_slides");
                uint32_t slides = WindowSlider::sharedInstance().readSlidesDone(currentStep);
                iteration.setAttribute("sim_slides", slides);



                if(verboseLogging)
                    log<codeLog::FILE_IO>("openPMD: meta: grid");
                std::string names[3] = {"cell_width", "cell_height", "cell_depth"};
                for(unsigned i = 0; i < 3; ++i)
                {
                    iteration.setAttribute(names[i], sim.scaledUnits.getCellExtent()[i]);
                }


                log<codeLog::FILE_IO>("openPMD: meta: units");
                iteration.setAttribute<double>("unit_energy", sim.unit.energyScale());
                iteration.setAttribute<double>("meters_per_code_length", sim.unit.length());
                iteration.setAttribute<double>("unit_speed", sim.unit.speed());
                iteration.setAttribute<double>("unit_time", sim.unit.time());
                iteration.setAttribute<double>("unit_mass", sim.unit.mass());
                iteration.setAttribute<double>("unit_charge", sim.unit.charge());
                iteration.setAttribute<double>("unit_efield", sim.unit.eFieldScale());
                iteration.setAttribute<double>("unit_bfield", sim.unit.bFieldScale());


                iteration.setAttribute("mue0", sim.scaledUnits.getPermeability());
                iteration.setAttribute("eps0", sim.scaledUnits.getPermittivity());

                if(verboseLogging)
                    log<codeLog::FILE_IO>("openPMD: ( end ) wite meta attributes.");
            }
        };
    }
}

#endif
