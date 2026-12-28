
#pragma once

#include <alpaka/alpaka.hpp>

#include <iostream>
#include <stdexcept>


#define ACCLIB_PRINT_ALPAKA_ERROR(msg)                                                                                 \
    do                                                                                                                \
    {                                                                                                                 \
        std::cerr << "[alpaka] Error: <" << __FILE__ << ">:" << __LINE__ << " " << msg << std::endl;                  \
    } while(false)

#define ACCLIB_PRINT_ALPAKA_ERROR_AND_THROW(msg)                                                                       \
    do                                                                                                                \
    {                                                                                                                 \
        ACCLIB_PRINT_ALPAKA_ERROR(msg);                                                                                \
        throw std::runtime_error(std::string("[alpaka] Error: ") + msg);                                              \
    } while(false)

#define ACCLIB_CHECK_ALPAKA_CALL(...)                                                                                  \
    do                                                                                                                \
    {                                                                                                                 \
        try                                                                                                           \
        {                                                                                                             \
            __VA_ARGS__;                                                                                              \
        }                                                                                                             \
        catch(std::exception const& e)                                                                                \
        {                                                                                                             \
            ACCLIB_PRINT_ALPAKA_ERROR_AND_THROW(e.what());                                                             \
        }                                                                                                             \
    } while(false)

#define ACCLIB_CHECK_ALPAKA_CALL_MSG(cmd, msg)                                                                         \
    do                                                                                                                \
    {                                                                                                                 \
        try                                                                                                           \
        {                                                                                                             \
            cmd;                                                                                                      \
        }                                                                                                             \
        catch(std::exception const& e)                                                                                \
        {                                                                                                             \
            ACCLIB_PRINT_ALPAKA_ERROR(std::string(e.what()) + "\n" + msg);                                             \
        }                                                                                                             \
    } while(false)

#define ACCLIB_CHECK_ALPAKA_CALL_NO_EXCEPT(...)                                                                        \
    do                                                                                                                \
    {                                                                                                                 \
        ACCLIB_CHECK_ALPAKA_CALL_MSG(__VA_ARGS__, "");                                                                 \
    } while(false)
