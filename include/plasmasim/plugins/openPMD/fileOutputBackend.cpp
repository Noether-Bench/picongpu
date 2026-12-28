
#if (ENABLE_PARTICLE_MESH_DATA == 1)

#    include <algorithm>
#    include <iterator>
#    include <sstream>

#    include <openPMD/openPMD.hpp>

namespace plasmasim::openPMD
{
    std::string describeExtensionList()
    {
        std::vector allExtensions = ::openPMD::getFileExtensions();
        std::vector<std::string> usableExtensions;
        std::copy_if(
            allExtensions.begin(),
            allExtensions.end(),
            std::back_inserter(usableExtensions),
            [](std::string const& s) { return s != "json" && s != "toml"; });
        if(usableExtensions.empty())
        {
            return "";
        }
        else
        {
            std::stringstream res;
            res << usableExtensions[0];
            for(size_t i = 1; i < usableExtensions.size(); ++i)
            {
                res << ", " << usableExtensions[i];
            }
            return res.str();
        }
    }
}

#endif
