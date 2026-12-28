#pragma once

#include "plasmasim/version.hpp"

#include <list>
#include <ostream>
#include <string>

namespace plasmasim
{
    std::list<std::string> collectSoftwareVersions(std::ostream& cliStream);
}
