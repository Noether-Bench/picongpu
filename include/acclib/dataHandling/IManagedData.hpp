
#pragma once

#include <string>

namespace acclib
{
    using DatasetKey = std::string;

    class IManagedData
    {
    public:
        virtual ~IManagedData() = default;
        virtual void synchronize() = 0;

        virtual DatasetKey getSimDataId() = 0;
    };
}
