
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/communication/IRankCommunicator.hpp"
#include "acclib/memory/dataRecords/Mask.hpp"

namespace acclib
{
    class CommunicatorHolder
    {
    public:
        IRankCommunicator& getCommLink() const
        {
            return *comm;
        }

        Mask const& getNeighborMask() const
        {
            return comm->getNeighborMask();
        }

        void setCommLink(IRankCommunicator& comm)
        {
            this->comm = &comm;
        }

    private:
        friend struct detail::Environment;

        CommunicatorHolder() = default;

        static CommunicatorHolder& sharedInstance()
        {
            static CommunicatorHolder instance;
            return instance;
        }

    private:
        IRankCommunicator* comm;
    };

}
