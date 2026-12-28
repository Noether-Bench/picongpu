

#pragma once

#include "plasmasim/random/seed/SeedSources.hpp"

#include <acclib/random/methods/methods.hpp>

namespace plasmasim
{
    namespace random
    {
        using Generator = acclib::random::methods::WeylXorMethod<>;

        using SeedSource = seed::Value<42>;
    }
}
