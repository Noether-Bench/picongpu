

#include "acclib/mappings/simulation/Filesystem.hpp"

#include "acclib/Environment.hpp"
#include "acclib/filesystem.hpp"
#include "acclib/mappings/simulation/DomainDecomposer.hpp"

namespace acclib
{
    void Filesystem::makeDirectory(std::string const dir) const
    {
        filesystemApi::create_directories(dir);
    }

    void Filesystem::applyDirectoryMode(std::string const dir) const
    {
        using namespace filesystemApi;
        permissions(
            dir,
            perms::owner_all | perms::group_read | perms::group_exec | perms::others_read | perms::others_exec);
    }

    void Filesystem::makeSharedDirectory(std::string const dir) const
    {
        makeDirectory(dir);
        applyDirectoryMode(dir);
    }

    std::string Filesystem::basename(std::string const inputFullPath) const
    {
        return filesystemApi::path(inputFullPath).filename().string();
    }
}
