
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include "plasmasim/defines.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/PhaseAxis.hpp"
#    include "plasmasim/plugins/SpaceMomentumHist/RangePair.hpp"

#    include <acclib/communication/comm_shared_defs.hpp>
#    include <acclib/dimensions/NdVector.hpp>
#    include <acclib/mappings/simulation/DomainDecomposer.hpp>
#    include <acclib/mappings/simulation/GridPartition.hpp>
#    include <acclib/math/vector/Int.hpp>
#    include <acclib/verify.hpp>

#    include <fstream>
#    include <sstream>
#    include <string>
#    include <utility>
#    include <vector>

#    include <mpi.h>
#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    class HostBufferWriter
    {
    public:
        template<typename T_Item, uint32_t T_bufDimension>
        void operator()(
            HostStore<T_Item, T_bufDimension>& hostHistogramBuffer,
            PhaseAxis const plot_axis,
            spaceMomentum::RangePair<scalar_X, scalar_X> const momentum_bounds,
            scalar_64 const momentum_unit,
            scalar_64 const unit,
            std::string const speciesLabel,
            std::string const file_extension,
            std::string const jsonConfig,
            uint32_t const currentStep,
            MPI_Comm mpiComm) const
        {
            using Type = T_Item;

            std::string axis_letters("xyz");
            std::ostringstream seriesPath;
            seriesPath << "spaceMomentum/PhaseSpace_" << speciesLabel << "_" << axis_letters.at(plot_axis.space) << "p"
                            << axis_letters.at(plot_axis.momentum) << "_%T." << file_extension;

            int size;
            REQUIRE_MPI_SUCCESS(MPI_Comm_size(mpiComm, &size));

            ::openPMD::Series series(seriesPath.str(), ::openPMD::Access::CREATE, mpiComm, jsonConfig);
            ::openPMD::Iteration iteration = series.iterations[currentStep];

            std::string const software("PlasmaSim");

            std::stringstream softwareVersion;
            softwareVersion << PLASMASIM_VERSION_MAJOR << "." << PLASMASIM_VERSION_MINOR << "."
                            << PLASMASIM_VERSION_PATCH;
            if(!std::string(PLASMASIM_VERSION_LABEL).empty())
                softwareVersion << "-" << PLASMASIM_VERSION_LABEL;
            series.setSoftware(software, softwareVersion.str());

            auto host_buffer_shape = hostHistogramBuffer.maxExtentND();

            uint32_t const slideCount = WindowSlider::sharedInstance().readSlidesDone(currentStep);
            GridPartition<spatialDims> const& gridPartition = Environment<spatialDims>::get().GridPartition();
            std::uint64_t const localAxisOffset = gridPartition.getLocalRegion().offset[plot_axis.space];
            std::uint64_t const localAxisSize = static_cast<size_t>(host_buffer_shape.y());
            std::uint64_t const wholeAxisSize = gridPartition.getGlobalRegion().size[plot_axis.space];
            ACCLIB_VERIFY(int(localAxisSize) == gridPartition.getLocalRegion().size[plot_axis.space]);

            ::openPMD::Extent global_histogram_extent{wholeAxisSize, static_cast<size_t>(host_buffer_shape.x())};

            ::openPMD::Offset global_histogram_offset{0, 0};
            std::uint64_t windowOriginOffset = 0;
            std::uint64_t globalWindowExtent = wholeAxisSize;
            if(plot_axis.space == PhaseAxis::y)
            {
                global_histogram_offset[0] = slideCount * localAxisSize;
                DomainSlice window = WindowSlider::sharedInstance().computeWindow(currentStep);
                windowOriginOffset = window.globalDimensions.offset[plot_axis.space];
                globalWindowExtent = window.globalDimensions.size[plot_axis.space];
            }

            ::openPMD::Offset local_histogram_offset{localAxisOffset, 0};
            ::openPMD::Extent local_histogram_extent{localAxisSize, static_cast<size_t>(host_buffer_shape.x())};

            std::ostringstream mesh_label;
            mesh_label << speciesLabel << "_" << axis_letters.at(plot_axis.space) << "p"
                        << axis_letters.at(plot_axis.momentum);

            int rank;
            REQUIRE_MPI_SUCCESS(MPI_Comm_rank(mpiComm, &rank));
            {
                std::stringstream offsetText, localExtentText, wholeExtentText;
                offsetText << "[" << local_histogram_offset[0] << ", " << local_histogram_offset[1] << "]";
                localExtentText << "[" << local_histogram_extent[0] << ", " << local_histogram_extent[1] << "]";
                wholeExtentText << "[" << global_histogram_extent[0] << ", " << global_histogram_extent[1] << "]";
                log<codeLog::FILE_IO>(
                    "Dump pointer %1% to %2% at offset %3% with size %4% for total size %5% for rank %6% / %7%")
                    % (hostHistogramBuffer.data()) % mesh_label.str() % offsetText.str() % localExtentText.str()
                    % wholeExtentText.str() % rank % size;
            }


            ::openPMD::Mesh mesh = iteration.meshes[mesh_label.str()];

            mesh.resetDataset({::openPMD::determineDatatype<Type>(), global_histogram_extent});
            std::shared_ptr<Type> data(hostHistogramBuffer.data(), [](auto const&) {});
            mesh.storeChunk<Type>(data, local_histogram_offset, local_histogram_extent);


            acclib::Selection<spatialDims> whole_domain = gridPartition.getGlobalRegion();
            acclib::Selection<spatialDims> grid_domain = gridPartition.getFullRegion();
            std::vector<int> wholeDomainCells{&whole_domain.size[0], &whole_domain.size[0] + spatialDims};
            std::vector<int> worldOffset{&whole_domain.offset[0], &whole_domain.offset[0] + spatialDims};
            std::vector<int> grid_domain_size{&grid_domain.size[0], &grid_domain.size[0] + spatialDims};
            std::vector<int> subdomainStart{&grid_domain.offset[0], &grid_domain.offset[0] + spatialDims};
            std::vector<std::string> whole_domain_axis_labels;
            if constexpr(spatialDims == AXES2)
            {
                whole_domain_axis_labels = {"y", "x"};
            }
            if constexpr(spatialDims == AXES3)
            {
                whole_domain_axis_labels = {"z", "y", "x"};
            }

            scalar_X const dr = sim.scaledUnits.getCellExtent()[plot_axis.space];

            mesh.setAttribute("wholeDomainCells", wholeDomainCells);
            mesh.setAttribute("worldOffset", worldOffset);
            mesh.setAttribute("grid_domain_size", grid_domain_size);
            mesh.setAttribute("subdomainStart", subdomainStart);
            mesh.setAttribute("whole_domain_axis_labels", whole_domain_axis_labels);
            mesh.setAttribute("totalDomainAxisLabels", whole_domain_axis_labels);
            mesh.setAttribute("_global_start", global_histogram_offset);
            mesh.setAttribute("_global_size", global_histogram_extent);
            mesh.setAxisLabels({plot_axis.spatialLabel(), plot_axis.momentumLabel()});
            mesh.setAttribute("sim_unit", unit);
            mesh.setUnitSI(unit);
            {
                using UD = ::openPMD::UnitDimension;
                mesh.setUnitDimension({{UD::I, 1.0}, {UD::T, 1.0}, {UD::L, -3.0}});
            }
            mesh.setAttribute("p_unit", momentum_unit);
            mesh.setAttribute("p_min", momentum_bounds.first);
            mesh.setAttribute("p_max", momentum_bounds.second);
            mesh.setGridGlobalOffset({windowOriginOffset * dr, momentum_bounds.first});
            mesh.setAttribute("movingWindowOffset", windowOriginOffset);
            mesh.setAttribute("movingWindowSize", globalWindowExtent);
            mesh.setAttribute("dr", dr);
            mesh.setAttribute("dV", sim.scaledUnits.getCellExtent().componentProduct());
            mesh.setGridSpacing(
                std::vector<scalar_X>{dr, (momentum_bounds.second - momentum_bounds.first) / global_histogram_extent[1]});
            mesh.setAttribute("dr_unit", sim.unit.length());
            iteration.setDt(sim.scaledUnits.getStepSize());
            iteration.setTimeUnitSI(sim.unit.time());
            mesh.setPosition(std::vector<float>{0.5, 0.5});

            eventHub::currentTransactionEvent().awaitTaskDone();

            iteration.close();
        }
    };

}

#endif
