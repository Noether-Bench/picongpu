
#pragma once

#include "plasmasim/defines.hpp"
#include "plasmasim/fields/injectedFieldModule/param.hpp"

#include <acclib/meta/conversion/ListOfTypes.hpp>
#include <acclib/meta/conversion/Unique.hpp>

#include <cstdint>
#include <type_traits>

namespace plasmasim::fields::injectedFieldModule
{
    using ActiveProfiles = acclib::MakeList_t<
        XLow,
        XHigh,
        YLow,
        YHigh,
        std::conditional_t<spatialDims == 3, acclib::MakeList_t<ZLow, ZHigh>, acclib::MakeList_t<>>>;

    using UniqueActiveProfiles = acclib::Distinct_t<ActiveProfiles>;
}
