
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/plugins/common/TimeStampLog.hpp"
#include "plasmasim/plugins/openPMD/Parameters.hpp"
#include "plasmasim/plugins/openPMD/toml.hpp"
#include "plasmasim/simulation/control/WindowSlider.hpp"

#include <acclib/math/Vector.hpp>
#include <acclib/particles/page_types.hpp>
#include <acclib/types.hpp>

#include <iostream>
#include <limits>
#include <list>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

#if (ENABLE_PARTICLE_MESH_DATA == 1)
#    include <openPMD/openPMD.hpp>
#endif

namespace plasmasim
{
    namespace openPMD
    {
        using namespace acclib;


        namespace po = boost::program_options;


#define FIELD_GROUP_PATH "fields"
#define SPECIES_GROUP_PATH "particles"

        template<typename T_ArrayLike, typename T_OutputVector = std::vector<typename std::remove_reference<T_ArrayLike>::type::type>>
        T_OutputVector toStdVector(T_ArrayLike const&);

        enum class SpeciesWriteMode
        {
            ADIOS,
            HDF5
        };



        class fileOutputBackend;
        class Help;

        struct WriterThreadState : WriterSettings
        {
#if (ENABLE_PARTICLE_MESH_DATA == 1)
            std::unique_ptr<::openPMD::Series> activeSeries;
#endif
            bool isRestartDump;

            bool isNoOutputStep(uint32_t const currentStep) const
            {
                return blankDumpStep >= 0 && static_cast<int64_t>(currentStep) == blankDumpStep;
            }

            MPI_Comm communicator;

            std::optional<std::string> finalBackendOptions;

            SpeciesWriteMode strategy = SpeciesWriteMode::ADIOS;

            TilingDesc* cellSetup = nullptr;

            ::openPMD::Access fileOpenMode = ::openPMD::Access::CREATE;

            std::vector<char> stagingGrid;

            DomainSlice window;

            NdVector<spatialDims> windowOriginInDomain;

            std::vector<double> times;

            static constexpr bool timeTraceEnabled =
#if CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES > 0
                true;
#else
                false;
#endif
            TimeStampLog<timeTraceEnabled> m_timeMarks{
#if CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES < 1
                "/dev/null"
#else
                []()
                {
#    if CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES
                    constexpr unsigned maxTraceFiles = CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES;
#    else
                    constexpr unsigned maxTraceFiles = 0;
#    endif
                    static DomainDecomposer<spatialDims>& gc = Environment<spatialDims>::get().DomainDecomposer();
                    auto const size = gc.getWorldSize();
                    auto const rank = gc.getRankInWorld();
                    std::string outputFile = "CODE_openPMD_TimeTrace_" + std::to_string(rank) + ".txt";
                    if(size <= maxTraceFiles)
                    {
                        return outputFile;
                    }
                    else
                    {
                        auto ceil_quotient = [](auto a, auto b) { return (a + b - 1) / b; };
                        size_t proposed_file_slot = ceil_quotient(rank * maxTraceFiles, size);
                        size_t file_owner_rank = (proposed_file_slot * size) / maxTraceFiles;
                        return rank == file_owner_rank ? outputFile : "/dev/null";
                    }
                }()
#endif
            };

            void releaseSeries();

            void loadFromConfig(
                Help&,
                size_t id,
                std::optional<uint32_t> currentStep,
                std::string const& dir,
                std::optional<std::string> file = {});

#if (ENABLE_PARTICLE_MESH_DATA == 1)
            template<unsigned DIM>
            ::openPMD::RecordComponent& setupRecordDataset(
                ::openPMD::RecordComponent& recordComponent,
                ::openPMD::Datatype datatype,
                acclib::math::UInt64<DIM> const& globalDimensions);

            ::openPMD::Series& openOutputSeries(::openPMD::Access at);
#endif
        };

        std::string describeExtensionList();
    }
}
