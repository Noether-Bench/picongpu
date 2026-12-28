

#pragma once

#include <boost/program_options/options_description.hpp>

#include <cstdint>
#include <list>
#include <stdexcept>
#include <string>
#include <vector>

namespace plasmasim
{
    namespace po = boost::program_options;

    class CliOptionParser
    {
    public:
        enum Status
        {
            success,
            exitAfterPrint,
            error
        };

        static CliOptionParser& sharedInstance();

        void registerOptions(po::options_description desc)
        {
            options.push_back(desc);
        }

        Status parse(int argc, char** argv);

    protected:
        CliOptionParser();

        CliOptionParser(CliOptionParser& cc);

        std::list<po::options_description> options;
    };

}
