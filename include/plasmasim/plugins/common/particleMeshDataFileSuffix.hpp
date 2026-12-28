
#pragma once

#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include <string>

#    include <openPMD/openPMD.hpp>

namespace plasmasim
{
    namespace openPMD
    {
        enum class FileBackendChoice
        {
            ADIOS,
            HDF5
        };

        inline std::string selectFileSuffix(FileBackendChoice ep = FileBackendChoice::ADIOS)
        {
            using EP = FileBackendChoice;
#    if openPMD_HAVE_ADIOS2
            auto pickAdiosSuffix = []()
            {
                auto supportedSuffixes = ::openPMD::getFileExtensions();
#        if ADIOS2_VERSION_MAJOR * 10000 + ADIOS2_VERSION_MINOR * 100 + ADIOS2_VERSION_PATCH >= 21000
#            if OPENPMDAPI_VERSION_GE(0, 15, 0)
                return "bp5";
#            else
                return "bp4";
#            endif
#        elif ADIOS2_VERSION_MAJOR * 10000 + ADIOS2_VERSION_MINOR * 100 + ADIOS2_VERSION_PATCH >= 20902
                if(std::find(supportedSuffixes.begin(), supportedSuffixes.end(), "bp5")
                   != supportedSuffixes.end())
                {
                    return "bp5";
                }
                else
                {
                    return "bp4";
                }
#        else
                return "bp4";
#        endif
            };
#    endif
#    if openPMD_HAVE_ADIOS2 && openPMD_HAVE_HDF5
            switch(ep)
            {
            case EP::ADIOS:
                return pickAdiosSuffix();
            case EP::HDF5:
                return "h5";
            }
            return "[openPMD::selectFileSuffix()] Unreachable!";
#    elif openPMD_HAVE_ADIOS2
            return pickAdiosSuffix();
#    elif openPMD_HAVE_HDF5
            return "h5";
#    else
            static_assert(
                false,
                "Error: openPMD API dependency is enabled but has neither ADIOS2 nor HDF5 backend available.");
#    endif
        }
    }
}

#endif
