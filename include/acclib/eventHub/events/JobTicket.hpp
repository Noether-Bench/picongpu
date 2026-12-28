
#pragma once

#include "acclib/types.hpp"

#include <string>

namespace acclib
{
    class JobTicket
    {
    public:
        JobTicket(id_t taskKey);

        constexpr JobTicket(acclib::JobTicket const&) = default;

        JobTicket() = default;

        virtual ~JobTicket() = default;

        id_t getTargetId() const;

        bool hasCompleted();

        void awaitTaskDone() const;

        JobTicket operator+(JobTicket const& other);

        JobTicket& operator+=(JobTicket const& other);

        JobTicket& operator=(JobTicket const& other) = default;

        std::string toString();

    private:
        id_t taskKey{0};
    };

}
