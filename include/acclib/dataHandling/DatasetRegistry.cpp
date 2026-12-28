

#include "acclib/dataHandling/DatasetRegistry.hpp"

#include "acclib/assert.hpp"
#include "acclib/dimensions/Definition.hpp"

#include <algorithm>
#include <list>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace acclib
{
    std::list<std::shared_ptr<IManagedData>>::iterator DatasetRegistry::findDatasetIter(DatasetKey id)
    {
        return std::find_if(
            datasets.begin(),
            datasets.end(),
            [&id](std::shared_ptr<IManagedData> data) -> bool { return data->getSimDataId() == id; });
    }

    bool DatasetRegistry::isMarkedToDrop(DatasetKey id)
    {
        return findDatasetIter(id) != datasets.end();
    }

    void DatasetRegistry::share(std::shared_ptr<IManagedData> const& data)
    {
        ACCLIB_ASSERT(data != nullptr);

        DatasetKey id = data->getSimDataId();

        log<libLog::ALLOCATION>("DatasetRegistry: data shared '%1%'") % id;

        if(isMarkedToDrop(id))
            throw std::runtime_error(buildDatasetErrorText("dataset ID already exists", id));

        datasets.push_back(data);
    }

    void DatasetRegistry::consume(std::unique_ptr<IManagedData> data)
    {
        std::shared_ptr<IManagedData> sharedDataHandle(std::move(data));
        share(sharedDataHandle);
    }

    void DatasetRegistry::deregister(DatasetKey id)
    {
        auto const it = findDatasetIter(id);

        if(it == datasets.end())
            throw std::runtime_error(buildDatasetErrorText("dataset not found", id));

        log<libLog::ALLOCATION>("DatasetRegistry: unshared '%1%' (%2% uses left)") % id % (it->use_count() - 1);

        datasets.erase(it);
    }

    void DatasetRegistry::clean()
    {
        log<libLog::ALLOCATION>("DatasetRegistry: being cleaned (%1% datasets left to unshare)") % datasets.size();

        while(!datasets.empty())
        {
            auto it = datasets.rbegin();
            log<libLog::ALLOCATION>("DatasetRegistry: unshared '%1%' (%2% uses left)") % (*it)->getSimDataId()
                % (it->use_count() - 1);
            datasets.pop_back();
        }
    }

    DatasetRegistry::~DatasetRegistry()
    {
        log<libLog::ALLOCATION>("DatasetRegistry: being destroyed (%1% datasets left to destroy)") % datasets.size();
        clean();
    }

    std::string DatasetRegistry::buildDatasetErrorText(char const* msg, DatasetKey id)
    {
        std::stringstream stream;
        stream << "DatasetRegistry: " << msg << " (" << id << ")";
        return stream.str();
    }
}
