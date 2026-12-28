
#include "plasmasim/versionReport.hpp"

#include <acclib/boost_compat.hpp>

#include <boost/version.hpp>
#include <boost/config.hpp>
#include <boost/preprocessor/stringize.hpp>

#ifdef __CUDACC_VER_MAJOR__
#    include <cuda.h>
#endif
#ifdef HIP_VERSION_MAJOR
#    include <hip/hip_version.h>
#endif
#if (defined(__CUDACC_VER_MAJOR__) || defined(HIP_VERSION_MAJOR))
#    include <mallocMC/version.hpp>
#endif
#include <mpi.h>
#if (ENABLE_PARTICLE_MESH_DATA == 1)
#    include <openPMD/openPMD.hpp>
#endif

#include <sstream>

namespace plasmasim
{
    std::list<std::string> collectSoftwareVersions(std::ostream& cliStream)
    {
        std::string const missingVersionTag("NOTFOUND");

        std::stringstream plasmasim;
        plasmasim << PLASMASIM_VERSION_MAJOR << "." << PLASMASIM_VERSION_MINOR << "." << PLASMASIM_VERSION_PATCH;
        if(std::string(PLASMASIM_VERSION_LABEL).size() > 0)
            plasmasim << "-" << PLASMASIM_VERSION_LABEL;

        std::stringstream buildType;
        buildType << BOOST_PP_STRINGIZE(CMAKE_BUILD_TYPE);

        std::stringstream os;
        os << BOOST_PP_STRINGIZE(CMAKE_SYSTEM);
        std::stringstream arch;
        arch << BOOST_PP_STRINGIZE(CMAKE_SYSTEM_PROCESSOR);

        std::stringstream cxx;
        std::stringstream compilerVersion;
        cxx << BOOST_PP_STRINGIZE(CMAKE_CXX_COMPILER_ID);
        compilerVersion << BOOST_PP_STRINGIZE(CMAKE_CXX_COMPILER_VERSION);

        std::stringstream cmake;
        cmake << BOOST_PP_STRINGIZE(CMAKE_VERSION);

#ifdef __CUDACC_VER_MAJOR__
        std::stringstream cuda;
        cuda << __CUDACC_VER_MAJOR__ << "." << __CUDACC_VER_MINOR__ << "." << __CUDACC_VER_BUILD__;
#endif
#ifdef HIP_VERSION_MAJOR
        std::stringstream hip;
        hip << HIP_VERSION_MAJOR << "." << HIP_VERSION_MINOR << "." << GPU_RUNTIME_VERSION_PATCH;
#endif

#if (defined(__CUDACC_VER_MAJOR__) || defined(HIP_VERSION_MAJOR))
        std::stringstream mallocMC;
        mallocMC << MALLOCMC_VERSION_MAJOR << "." << MALLOCMC_VERSION_MINOR << "." << MALLOCMC_VERSION_PATCH;
#endif

        std::stringstream boost;
        boost << int(BOOST_VERSION / 100000) << "." << int(BOOST_VERSION / 100 % 1000) << "."
              << int(BOOST_VERSION % 100);

        std::stringstream mpiStandardVersion;
        std::stringstream mpiImplName;
        std::stringstream mpiImplVersion;
        mpiStandardVersion << MPI_VERSION << "." << MPI_SUBVERSION;
#if defined(OMPI_MAJOR_VERSION)
        mpiImplName << "OpenMPI";
        mpiImplVersion << OMPI_MAJOR_VERSION << "." << OMPI_MINOR_VERSION << "." << OMPI_RELEASE_VERSION;
#elif defined(MPICH_VERSION)
        mpiImplName << "MPICH";
        mpiImplVersion << MPICH_VERSION;
#else
        mpiImplName << "unknown";
        mpiImplVersion << "unknown";
#endif

#if (ENABLE_PARTICLE_MESH_DATA == 1)
        std::string openPMD = openPMD::getVersion();
#else
        std::string openPMD = missingVersionTag;
#endif

        cliStream << "PlasmaSim: " << plasmasim.str() << std::endl;
        cliStream << "  Build-Type: " << buildType.str() << std::endl;
        cliStream << "  Commit:     " << PLASMASIM_GIT_COMMIT << std::endl << std::endl;
        cliStream << "Third party:" << std::endl;
        cliStream << "  OS:         " << os.str() << std::endl;
        cliStream << "  arch:       " << arch.str() << std::endl;
        cliStream << "  CXX:        " << cxx.str() << " (" << compilerVersion.str() << ")" << std::endl;
        cliStream << "  CMake:      " << cmake.str() << std::endl;
#ifdef __CUDACC_VER_MAJOR__
        cliStream << "  CUDA:       " << cuda.str() << std::endl;
#endif
#ifdef HIP_VERSION_MAJOR
        cliStream << "  HIP:        " << hip.str() << std::endl;
#endif
#if (defined(__CUDACC_VER_MAJOR__) || defined(HIP_VERSION_MAJOR))
        cliStream << "  mallocMC:   " << mallocMC.str() << std::endl;
#endif
        cliStream << "  Boost:      " << boost.str() << std::endl;
        cliStream << "  MPI:        " << std::endl
                << "    standard: " << mpiStandardVersion.str() << std::endl
                << "    flavor:   " << mpiImplName.str() << " (" << mpiImplVersion.str() << ")" << std::endl;
        cliStream << "  openPMD:    " << openPMD << std::endl;

        std::list<std::string> software;
        software.push_back(std::string("PlasmaSim/") + plasmasim.str());
        software.push_back(cxx.str() + std::string("/") + compilerVersion.str());
        software.push_back(std::string("CMake/") + cmake.str());
#ifdef __CUDACC_VER_MAJOR__
        software.push_back(std::string("CUDA/") + cuda.str());
#endif
#ifdef HIP_VERSION_MAJOR
        software.push_back(std::string("HIP/") + hip.str());
#endif
        software.push_back(std::string("Boost/") + boost.str());
        software.push_back(mpiImplName.str() + std::string("/") + mpiImplVersion.str());
#if (defined(__CUDACC_VER_MAJOR__) || defined(HIP_VERSION_MAJOR))
        software.push_back(std::string("mallocMC/") + mallocMC.str());
#endif
        if(openPMD.compare(missingVersionTag) != 0)
            software.push_back(std::string("openPMD/") + openPMD);

        return software;
    }
}
