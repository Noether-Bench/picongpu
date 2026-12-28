
#include "acclib/eventHub/Manager.hpp"

#include "acclib/assert.hpp"
#include "acclib/eventHub/queues/QueueRing.hpp"

#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <set>


namespace acclib
{
    Manager::~Manager()
    {
        drainAllTasks();
        ACCLIB_ASSERT(steppedTasks.size() == 0u);
    }

    bool Manager::execute(id_t awaitedTask)
    {
#ifdef TRACE_EVENTS
        static int prev_depth = 0;
        static int deep = -1;
        static int counter = 0;
        ++counter;

        deep++;
        if(deep > prev_depth)
        {
            prev_depth = deep;
        }
#endif

        static auto cooperativeIter = steppedTasks.begin();
        if(cooperativeIter == steppedTasks.end())
            cooperativeIter = steppedTasks.begin();
        while(cooperativeIter != steppedTasks.end())
        {
            id_t id = cooperativeIter->first;
            IJob* pendingTask = cooperativeIter->second;
            ACCLIB_ASSERT(pendingTask != nullptr);
            ++cooperativeIter;
            if(!pendingTask->execute())
                continue;

            auto it = steppedTasks.find(id);
            if(it != steppedTasks.end())
            {
                steppedTasks.erase(id);
                delete pendingTask;
            }
        }

        static auto iter = tasks.begin();

        if(iter == tasks.end())
            iter = tasks.begin();

        while(iter != tasks.end())
        {
            id_t id = iter->first;
            IJob* pendingTask = iter->second;
            ACCLIB_ASSERT(pendingTask != nullptr);
            ++iter;
#ifdef TRACE_EVENTS
            if(counter == 500000)
                std::cout << pendingTask->toString() << " " << eventWaitTasks.size() << std::endl;
#endif
            if(!pendingTask->execute())
                continue;

            if(lookupActiveTask(id) == pendingTask)
            {
                tasks.erase(id);
                delete pendingTask;
            }
#ifdef TRACE_EVENTS
            counter = 0;
#endif

            if(awaitedTask == id)
            {
                iter = tasks.end();
#ifdef TRACE_EVENTS
                --deep;
#endif
                return true;
            }
        }

#ifdef TRACE_EVENTS
        --deep;
#endif

        return false;
    }

    void Manager::event(id_t passiveTaskKey, EventType, INoticeData*)
    {
        eventWaitTasks.erase(passiveTaskKey);
    }

    IJob* Manager::lookupTask(id_t taskKey) const
    {
        if(taskKey == 0)
            return nullptr;
        IJob* passiveHit = lookupPassiveTask(taskKey);
        if(passiveHit != nullptr)
            return passiveHit;

        return lookupActiveTask(taskKey);
    }

    IJob* Manager::lookupPassiveTask(id_t taskKey) const
    {
        auto passiveIter = eventWaitTasks.find(taskKey);
        if(passiveIter != eventWaitTasks.end())
            return passiveIter->second;
        return nullptr;
    }

    IJob* Manager::lookupActiveTask(id_t taskKey) const
    {
        auto it = tasks.find(taskKey);
        if(it != tasks.end())
            return it->second;
        return nullptr;
    }

    void Manager::awaitTaskDone(id_t taskKey)
    {
        if(taskKey == 0)
            return;
        IJob* task = lookupPassiveTask(taskKey);
        if(task != nullptr)
        {
            do
            {
                this->execute();
            } while(lookupPassiveTask(taskKey) != nullptr);

            return;
        }

        task = lookupActiveTask(taskKey);
        if(task != nullptr)
        {
            do
            {
                if(this->execute(taskKey))
                    return;
            } while(lookupActiveTask(taskKey) != nullptr);
        }
    }

    void Manager::drainAllTasks()
    {
        while(tasks.size() != 0 || eventWaitTasks.size() != 0)
        {
            this->execute();
        }
        ACCLIB_ASSERT(tasks.size() == 0);
    }

    void Manager::registerTask(IJob* task)
    {
        ACCLIB_ASSERT(task != nullptr);
        tasks[task->getJobId()] = task;
    }

    void Manager::registerCooperativeTask(IJob* task)
    {
        ACCLIB_ASSERT(task != nullptr);
        steppedTasks[task->getJobId()] = task;
    }

    void Manager::registerPassiveTask(IJob* task)
    {
        ACCLIB_ASSERT(task != nullptr);

        task->attachSubscriber(this);
        eventWaitTasks[task->getJobId()] = task;
    }

    std::size_t Manager::taskCount()
    {
        for(auto iter = tasks.begin(); iter != tasks.end(); ++iter)
        {
            if(iter->second != nullptr)
            {
                std::cout << iter->first << " = " << iter->second->toString() << std::endl;
            }
        }
        return tasks.size();
    }

}
