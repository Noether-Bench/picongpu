
#pragma once

#include "plasmasim/logging.hpp"

#include <acclib/filesystem.hpp>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

namespace plasmasim
{
    inline bool loadTextCheckpoint(
        std::string filename,
        uint32_t restartIteration,
        std::string const resumeFolder,
        std::ofstream& dumpFile)
    {
        std::stringstream stepStream;
        stepStream << restartIteration;

        filesystemApi::path src(resumeFolder + std::string("/") + filename + std::string(".") + stepStream.str());
        filesystemApi::path dst(filename);

        if(!filesystemApi::exists(src))
        {
            log<codeLog::FILE_IO>("ExtensionType restart file: %1% was not found. \
                                       --> Starting plugin from current time step.")
                % src;
            return true;
        }
        else
        {
            if(dumpFile.is_open())
                dumpFile.close();

            filesystemApi::copy_file(src, dst, filesystemApi::copy_options::overwrite_existing);

            dumpFile.open(filename.c_str(), std::ofstream::out | std::ostream::app);
            if(!dumpFile)
            {
                std::cerr << "[ExtensionType] Can't open file '" << filename << "', output disabled" << std::endl;
                return false;
            }
            return true;
        }
    }

    inline void saveTextCheckpoint(
        std::string filename,
        uint32_t currentStep,
        std::string const checkpointFolder,
        std::ofstream& dumpFile)
    {
        dumpFile.flush();

        std::stringstream stepStream;
        stepStream << currentStep;

        filesystemApi::path src(filename);
        filesystemApi::path dst(checkpointFolder + std::string("/") + filename + std::string(".") + stepStream.str());

        filesystemApi::copy_file(src, dst, filesystemApi::copy_options::overwrite_existing);
    }

}
