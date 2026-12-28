
#pragma once

#include "acclib/Environment_iface.hpp"
#include "acclib/eventHub/tasks/IJob.hpp"

#include <map>
#include <set>

namespace acclib
{
    class JobTicket;

    class Manager : public INoticeObserver
    {
    public:
        using TaskTable = std::map<id_t, IJob*>;
        using TaskIdSet = std::set<id_t>;

        bool execute(id_t awaitedTask = 0);

        void event(id_t passiveTaskKey, EventType type, INoticeData* data) override;


        IJob* lookupTask(id_t taskKey) const;

        void awaitTaskDone(id_t taskKey);

        template<typename T_Callable>
        void awaitCondition(T_Callable&& func)
        {
            while(!func())
            {
                this->execute();
            }
        }

        void drainAllTasks();

        void registerTask(IJob* task);

        void registerCooperativeTask(IJob* task);

        void registerPassiveTask(IJob* task);


        std::size_t taskCount();

        Manager(Manager const& cc) = delete;

        static Manager& sharedInstance()
        {
            static Manager instance;
            return instance;
        }

    private:
        friend struct detail::Environment;

        IJob* lookupPassiveTask(id_t taskKey) const;

        IJob* lookupActiveTask(id_t taskKey) const;

        Manager() = default;
        ~Manager() override;

        TaskTable tasks;
        TaskTable eventWaitTasks;
        TaskTable steppedTasks;
    };

}
