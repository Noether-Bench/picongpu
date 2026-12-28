
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/eventHub/tasks/DeviceJob.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    template<typename T_InBuffer, typename T_OutBuffer>
    class CopyJob : public DeviceJob
    {
        static_assert(std::is_same_v<typename T_InBuffer::FieldViewType, typename T_OutBuffer::FieldViewType>);

    public:
        CopyJob(T_InBuffer& src, T_OutBuffer& dst) : DeviceJob(), source(&src), destination(&dst)
        {
        }

        ~CopyJob()
        {
            notify(this->jobId, COPY, nullptr);
        }

        bool runStep() override
        {
            return hasCompleted();
        }

        void event(id_t, EventType, INoticeData*) override
        {
        }

        void init() override
        {
            if(source->isPacked() && destination->isPacked())
            {
                auto src = source->asFlatView();
                auto size = alpaka::getExtents(src);
                destination->applySize(size[0]);
                if(size[0] != 0)
                {
                    auto queue = this->getBackendQueue();
                    alpaka::memcpy(queue, destination->asFlatView(), src, size);
                }
            }
            else
            {
                size_t currentSize = source->size();
                destination->applySize(currentSize);
                auto totalExtentND = source->totalExtentND(currentSize);
                auto queue = this->getBackendQueue();
                alpaka::memcpy(queue, destination->getPtrView(), source->getPtrView(), totalExtentND.toMemoryIndexVec());
            }

            this->activate();
        }

        std::string toString() override
        {
            return "CopyJob";
        }

    protected:
        T_InBuffer* source;
        T_OutBuffer* destination;
    };

}
