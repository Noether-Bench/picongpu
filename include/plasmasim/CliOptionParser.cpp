
#include "plasmasim/CliOptionParser.hpp"

#include "plasmasim/debug/PlasmaSimVerbose.hpp"
#include "plasmasim/versionReport.hpp"

#include <boost/program_options.hpp>
#include <boost/program_options/cmdline.hpp>
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/variables_map.hpp>

#include <fstream>
#include <iostream>
#include <sstream>

namespace plasmasim
{
    namespace
    {
        void warnDeprecatedOptions(boost::program_options::variables_map const& vm)
        {
            using acclib::log;
            using Level = PlasmaSimVerbose::MODEL_EVENTS;
        }

    }

    CliOptionParser::CliOptionParser() = default;

    CliOptionParser::CliOptionParser(CliOptionParser&)
    {
    }

    template<class T>
    bool from_string(T& t, std::string const& s, std::ios_base& (*f)(std::ios_base&) )
    {
        std::istringstream iss(s);
        if((iss >> f >> t).fail())
            throw std::invalid_argument("convertion invalid!");

        return true;
    }

    CliOptionParser& CliOptionParser::sharedInstance()
    {
        static CliOptionParser instance;
        return instance;
    }

    CliOptionParser::Status CliOptionParser::parse(int argc, char** argv)
    {
        namespace po = boost::program_options;

        try
        {
            std::stringstream usage_text_stream;
            usage_text_stream << "Usage plasmasim [-d dx=1 dy=1 dz=1] -g width height depth [options]" << std::endl;

            po::options_description desc(usage_text_stream.str());

            std::vector<std::string> config_path_list;

            desc.add_options()("help,h", "print help message and exit")(
                "validate",
                "validate command line parameters and exit")("version,v", "print version information and exit")(
                "config,c",
                po::value<std::vector<std::string>>(&config_path_list)->multitoken(),
                "Config file(s)");

            for(auto iter = options.begin(); iter != options.end(); ++iter)
                desc.add(*iter);

            po::variables_map vm;
            po::store(po::parse_command_line(argc, argv, desc), vm);

            if(vm.count("config"))
            {
                std::vector<std::string> config_option_paths = vm["config"].as<std::vector<std::string>>();

                for(auto iter = config_option_paths.begin(); iter != config_option_paths.end(); ++iter)
                {
                    std::ifstream config_input_stream(iter->c_str());
                    if(!config_input_stream)
                    {
                        std::cerr << "Cannot open config file: " << *iter << std::endl;
                        return Status::error;
                    }
                    po::store(po::parse_config_file(config_input_stream, desc), vm);
                }
            }

            po::notify(vm);

            if(vm.count("help"))
            {
                std::cout << desc << "\n";
                return Status::exitAfterPrint;
            }
            if(vm.count("version"))
            {
                void(collectSoftwareVersions(std::cout));
                return Status::exitAfterPrint;
            }
            if(argc == 1)
            {
                std::cerr << desc << "\n";
                return Status::error;
            }

            warnDeprecatedOptions(vm);

            if(vm.count("validate"))
            {
                return Status::exitAfterPrint;
            }
        }
        catch(po::error const& e)
        {
            std::cerr << e.what() << std::endl;
            return Status::error;
        }

        return Status::success;
    }

}
