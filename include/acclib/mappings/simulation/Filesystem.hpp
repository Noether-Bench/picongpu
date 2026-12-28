
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/types.hpp"

#include <string>

namespace acclib
{
    class Filesystem
    {
    public:
        void makeDirectory(std::string const dir) const;
        void applyDirectoryMode(std::string const dir) const;

        void makeSharedDirectory(std::string const dir) const;

        std::string basename(std::string const inputFullPath) const;

        static Filesystem& get()
        {
            static Filesystem instance;
            return instance;
        }

    private:
        Filesystem() = default;

        Filesystem(Filesystem const& fs) = default;
    };

}
