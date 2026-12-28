
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/dataHandling/IManagedData.hpp"
#include "acclib/debug/AccLibVerbose.hpp"

#include <list>
#include <memory>
#include <stdexcept>

namespace acclib
{
    namespace detail
    {
        struct Environment;
    }

    class DatasetRegistry
    {
    private:
        std::list<std::shared_ptr<IManagedData>>::iterator findDatasetIter(DatasetKey id);

    public:
        bool isMarkedToDrop(DatasetKey id);

        void share(std::shared_ptr<IManagedData> const& data);

        void consume(std::unique_ptr<IManagedData> data);

        void deregister(DatasetKey id);

        void clean();

        template<class TYPE>
        std::shared_ptr<TYPE> get(DatasetKey id)
        {
            auto it = findDatasetIter(id);

            if(it == datasets.end())
                throw std::runtime_error(buildDatasetErrorText("Invalid dataset ID", id));

            log<libLog::ALLOCATION>("DatasetRegistry: sharing access to '%1%' (%2% uses)") % id % (it->use_count());
            return std::static_pointer_cast<TYPE>(*it);
        }

    private:
        friend struct detail::Environment;

        static DatasetRegistry& sharedInstance()
        {
            static DatasetRegistry instance;
            return instance;
        }

        DatasetRegistry() = default;

        virtual ~DatasetRegistry();

        std::string buildDatasetErrorText(char const* msg, DatasetKey id);

        std::list<std::shared_ptr<IManagedData>> datasets;
    };

}
