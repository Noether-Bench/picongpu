
#include <acclib/boost_compat.hpp>

#include "plasmasim/CliOptionParser.hpp"
#include "plasmasim/simulation/control/RunLauncher.hpp"

#include <acclib/Environment.hpp>
#include <acclib/types.hpp>

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>
#include <typeinfo>

int executeSimulation(int argc, char** argv)
{
    using namespace plasmasim;

    int exitStatus = EXIT_FAILURE;
    {
        auto sim = ::plasmasim::RunLauncher{};
        auto const argsParseStatus = sim.parseArguments(argc, argv);

        switch(argsParseStatus)
        {
        case CliOptionParser::Status::error:
            exitStatus = EXIT_FAILURE;
            break;
        case CliOptionParser::Status::success:
            sim.load();
            sim.start();
            sim.markUnloaded();
            [[fallthrough]];
        case CliOptionParser::Status::exitAfterPrint:
            exitStatus = 0;
            break;
        };
    }

    acclib::Environment<>::get().finalize();

    return exitStatus;
}

int main(int argc, char** argv)
{
    try
    {
        return executeSimulation(argc, argv);
    }
    catch(std::exception const& ex)
    {
        auto const exceptionTypeName = std::string(typeid(ex).name());
        std::cerr << "Unhandled exception of type '" + exceptionTypeName + "' with message '" + ex.what() + "', terminating\n";
        return EXIT_FAILURE;
    }
    catch(...)
    {
        std::cerr << "Unhandled exception of unknown type, terminating\n";
        return EXIT_FAILURE;
    }
}
