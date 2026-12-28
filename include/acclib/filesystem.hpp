
#pragma once

#if (ACCLIB_USE_STD_EXPERIMENTAL_FILESYSTEM == 1)
#    include <experimental/filesystem>
namespace filesystemApi = std::experimental::filesystem;
#else
#    include <filesystem>
namespace filesystemApi = std::filesystem;
#endif
